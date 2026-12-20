"""Bind C1 to archived A3 points, optionally restricted to a verified B2/B3 series."""
from __future__ import annotations

from collections import defaultdict
import json
from pathlib import Path

from . import response
from .errors import SmjError
from .provenance import canonical_json
from .response_grid import axis
from .response_input import Archive, InputError, verify_inputs
from .series_input import read_response
from .siesta.checks import load_requests, verify_checks
from .siesta.io import sha


def _series(path, data):
    from .series import build_series

    p = data["parameters"]
    file = Path(path).resolve()
    p.update(series=str(file), series_sha256=sha(file))
    doc = json.loads(file.read_bytes())
    if not isinstance(doc, dict) or doc.get("schema") != "smj.series.v1":
        raise ValueError("--series 需要 smj.series.v1")
    settings = doc["parameters"]
    if (settings.get("response") != p["response"]
            or settings.get("response_sha256") != p["response_sha256"]):
        raise ValueError("hash_mismatch: --series 必须引用本次 response.json 的路径和摘要")
    if canonical_json(build_series(settings["manifest"])) != canonical_json(doc):
        raise ValueError("identity_conflict: --series 与原始清单、成员或分组不一致，请重新导出")
    p.update(manifest=settings["manifest"], manifest_sha256=settings["manifest_sha256"])
    data.update(series_members=doc["rows"], series_sources=doc["sources"], series_issues=doc["issues"])
    return {m["source_id"]: m for m in doc["rows"] if m["destination"] == "eligible"}


def _index(doc):
    sources = doc["sources"]
    ids = {s["source_id"] for s in sources}
    if (not sources or len(ids) != len(sources)
            or any(not Path(s["run_dir"]).is_absolute() for s in sources)
            or len({Path(s["run_dir"]).resolve() for s in sources}) != len(ids)):
        raise ValueError("identity_conflict: response.json 需要唯一的 source_id 及绝对运行路径")
    index = {sid: defaultdict(list) for sid in ids}
    for key in ("rows", "checks", "issues", "k_contributions"):
        for item in doc.get(key, []):
            if item["source_id"] not in ids:
                raise ValueError(f"identity_conflict: {key} 含未知 source_id")
            index[item["source_id"]][key].append(item)
    peers, first, duplicates = defaultdict(list), {}, {}
    for s in sources:
        batch = index[s["source_id"]]
        if not batch["rows"]:
            raise ValueError(f"{s['source_id']}: 缺少响应行，请重新导出")
        digest = next((f["sha256"] for f in s["files"] if f["path"] == s.get("spectrum_file")), None)
        if digest and s["status"] != "invalid":
            peers[digest].append(s)
            if any(r["G_over_G0"] is not None for r in batch["rows"]):
                key = digest, s["temperature_K"] if doc["parameters"]["temperatures_K"] is None else None
                duplicates[s["source_id"]] = first.get(key)
                first.setdefault(key, s["source_id"])
    conflicts = set()
    for digest, group in peers.items():
        if any(len({s[k] for s in group if s[k] is not None}) > 1
               for k in ("protocol_sha256", "geometry_sha256", "molecule_sha256", "backend")):
            conflicts.add(digest)
    return index, conflicts, duplicates


def _replay(source, batch, upstream, requests, member):
    """Never add new grid points. Resolve single-source failures independently."""
    verify_inputs({}, [source])
    archive = Archive(source["run_dir"])
    if member:
        # build_series just replayed this exact total point, including checks.
        spectrum = archive.load()
        rows = [r for r in batch["rows"] if r["channel"] == "total" and all(
            r[k] == member[k] for k in ("temperature_K", "delta_mu_eV"))]
        if len(rows) != 1:
            raise InputError("identity_conflict", "系列条件没有唯一 total 响应")
        return spectrum, rows
    temps = upstream["temperatures_K"]
    if temps is not None:
        temps = axis(temps, "--temperatures-k")
    shifts = upstream["delta_mu_eV"]
    shifts = [0.] if shifts == 0. else axis(shifts, "--delta-mu-ev")
    expected = {(t, d) for t in temps or [source["temperature_K"]] for d in shifts}
    if {(r["temperature_K"], r["delta_mu_eV"]) for r in batch["rows"]} != expected:
        raise InputError("response_mismatch", "温度或 Δμ 与响应参数不符")
    selected = None if requests is None else [
        r for r in requests if archive.root in (r.get("refined"), r.get("reference"), r.get("variant"))]
    spectrum, actual = response.read_archive(archive, selected, temps, shifts, upstream["k_resolved"])
    if spectrum is None:
        issue = actual[2][0]
        raise InputError(issue["code"], issue["reason"])
    for key, value in archive.info.items():
        if key != "duplicate_of" and source.get(key) != value:
            code = "hash_mismatch" if key.endswith("_sha256") else "identity_conflict"
            raise InputError(code, f"response.json 来源字段 {key} 与归档不一致")
    states = {r["status"] for r in actual[0]}
    if source["status"] != (actual[0][0]["status"] if len(states) == 1 else "partial"):
        raise InputError("response_mismatch", "response.json 来源状态与原谱复核不符")
    for key, records in zip(("rows", "checks", "issues", "k_contributions"), actual):
        if canonical_json(batch[key]) != canonical_json(records):
            raise InputError("response_mismatch", f"response.json 的 {key} 与原谱复核不符，请重新导出")
    return spectrum, actual[0]


def bind(data, path, expected_digest, series, *, source_ids=None):
    """Replay C1/C2 inputs; audit duplicate identities batch-wide, read only requested runs."""
    p = data["parameters"]
    file = Path(path).resolve()
    p.update(response=str(file), response_sha256=sha(file))
    if expected_digest is not None and expected_digest != p["response_sha256"]:
        raise ValueError(f"hash_mismatch: {file} 与 --response-sha256 不符，请核对版本")
    doc = read_response(file)
    upstream = doc["parameters"]
    p.update(response_parameters=upstream, response_tool_version=doc["tool_version"])
    if (upstream.get("L0_floor") != response.L0_FLOOR or upstream.get("variance_rtol") != response.VARIANCE_RTOL
            or upstream.get("negative_tolerance") != response.NEGATIVE_TOLERANCE
            or type(upstream.get("k_resolved")) is not bool
            or upstream.get("temperature") != ("as_collected" if upstream["temperatures_K"] is None else "specified")):
        raise ValueError("response.json 数值规则不符，请使用当前版本重新导出")
    index, conflicts, duplicates = _index(doc)
    members = None if series is None else _series(series, data)
    requests = None
    if "checks" in upstream:
        p.update(checks=upstream["checks"], checks_sha256=upstream["checks_sha256"])
        verify_inputs(p, [])
        requests = load_requests(p["checks"])
    data.update(sources=doc["sources"], checks=doc["checks"], issues=list(doc["issues"]))
    for source in data["sources"]:
        sid = source["source_id"]
        if source_ids is not None and sid not in source_ids:
            continue
        if members is not None and sid not in members:
            continue
        member = None if members is None else members[sid]
        batch = index[sid]
        if source["status"] == "invalid" or (source["status"] == "unavailable" and not source.get("energy_reference")):
            row = batch["rows"][0]
            yield source, None, [], member, row["reason_codes"] or ["missing_spectrum"]
            continue
        try:
            if not source.get("spectrum_sha256"):
                raise InputError("hash_mismatch", "有效响应缺少谱摘要，请重新导出")
            if source.get("duplicate_of") != duplicates.get(sid):
                raise InputError("identity_conflict", "重复谱标记与同条件来源不符")
            if source["spectrum_sha256"] in conflicts:
                raise InputError("identity_conflict", "同谱对应不一致的分子、协议、几何或后端")
            if source.get("energy_reference") != "E-E_F [eV]":
                raise InputError("unknown_reference", "需核对相对 E_F 的 eV 能轴后重新导出响应")
            spectrum, points = _replay(source, batch, upstream, requests, member)
        except (OSError, ValueError, TypeError, KeyError, SmjError, ArithmeticError) as exc:
            code = getattr(exc, "code", "invalid_input")
            data["issues"].append(dict(source_id=sid, code=code, fields=["spectrum", "response"],
                                       reason=f"{source['run_dir']}: {exc}", missing_files=[]))
            yield source, None, [], member, [code]
            continue
        yield source, spectrum, points, member, []


def verify(data):
    """Close the read/write gap without treating a rejected archive as usable."""
    p = data["parameters"]
    ids = {r["source_id"] for r in data["rows"] if r["channel"] is not None}
    verify_inputs(p, [s for s in data["sources"] if s["source_id"] in ids])
    checks = data["checks"]
    if "series" in p:
        if sha(p["series"]) != p["series_sha256"]:
            raise ValueError("hash_mismatch: --series 在分析期间发生变化")
        verify_inputs({}, data["series_sources"])
        checks = [c for s in data["series_sources"] for c in s["checks"]]
    verify_checks(checks, ids)
