"""B2/B3: auditable distributions and requested, within-protocol comparisons."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import __version__
from .errors import SmjError
from .series_analysis import analyze
from .response_input import verify_inputs
from .series_input import collect, read_plan
from .series_protocol import differences, matched_key, protocol, signature
from .siesta.checks import verify_checks
from .siesta.io import dump

FLOW = ("invalid", "missing", "failed", "partial_chain", "migrated", "protocol_mismatch", "duplicate", "eligible")
METRICS = ("G_over_G0", "log10_G_over_G0", "S_uV_per_K")
JOINTS = ("G_S_joint", "log_G_S_joint")
STATS = ("n", "min", "max", "q25", "median", "q75")
UNITS = dict(temperature_K="K", delta_mu_eV="eV", G_over_G0="1", log10_G_over_G0="1",
             G_S="S", S_uV_per_K="uV/K", left_distance_A="angstrom", right_distance_A="angstrom")


def distributions(samples):
    """Samples have already passed selection and de-duplication. Pair within rows only."""
    data = {k: dict(points=[], member_ids=[]) for k in (*METRICS, *JOINTS)}
    for row in samples:
        g, s = row["G_over_G0"], row["S_uV_per_K"]
        log = math.log10(g) if g is not None and g > 0 else None
        for key, value in zip(data, (g, log, s, [g, s], [log, s])):
            if value is not None and not (isinstance(value, list) and None in value):
                data[key]["member_ids"].append(row["member_id"])
                data[key]["points"].append(value)
    for key, d in data.items():
        points = d["points"]
        d["n"] = len(points)
        if key in METRICS:
            d.update(range=[min(points), max(points)] if len(points) >= 2 else None,
                     median=None, q25=None, q75=None)
            if len(points) >= 5:
                d["q25"], d["median"], d["q75"] = np.quantile(points, [.25, .5, .75], method="linear").tolist()
    return data


def _note(row, destination, code, reason, fields=(), missing=()):
    if destination:
        row["_flags"].add(destination)
    if code not in row["reason_codes"]:
        row["reason_codes"].append(code)
        row["_issues"].append(dict(member_id=row["member_id"], source_id=row["source_id"], code=code,
                                   reason=reason, fields=list(fields), missing_files=list(missing)))


def _row(m, source, p):
    contact = source["contact"]
    sides = contact.get("sides", {})
    point = {} if "run_dir" in m else source.get("point", {})
    r = dict.fromkeys(UNITS)
    r.update(m, temperature_K=p["temperature_K"], delta_mu_eV=p["delta_mu_eV"], channel="total",
             axis=p["axis"], pair_id=m.get("pair_id"), group_id=None, duplicate_of=None,
             geometry_kind=contact.get("geometry_kind"), reason_codes=[], mismatch_fields=[],
             _flags=set(), _issues=[], _key={})
    r.update({k: source.get(k) for k in ("run_dir", "backend", "job_id", "chain_status", "original_verdict",
                                         "spectrum_sha256", "geometry_sha256", "protocol_sha256", "molecule_sha256")})
    r["evidence_scope"] = None
    if "run_dir" in m:
        r.update(original_verdict=None, spectrum_sha256=None)
    if source.get("binding_error"):
        _note(r, "invalid", *source["binding_error"], ["response"])
    for issue in source.get("contact_issues", []):
        destination = {"unavailable": "missing", "invalid": "invalid"}.get(contact["status"], "protocol_mismatch")
        _note(r, destination, issue["code"], issue["reason"], issue["fields"])
    if not sides:
        _note(r, "missing", "missing_contacts", "缺少可核验的双侧实际接触", ["sides"])
    if not point and not source.get("binding_error"):
        _note(r, "missing", "missing_response", "未找到同一来源、温度和 Δμ 的 total 响应", ["response"])
    if source.get("chain_status") != "all_collected":
        _note(r, "partial_chain", "partial_chain", "未记录完整电子链采集", ["chain_status"])
    if source.get("failed_stages"):
        _note(r, "failed", "stage_failed", "原链存在失败阶段", source["failed_stages"])
    if r["original_verdict"] not in (None, "passed", "failed", "inconclusive", "not_assessed"):
        _note(r, "invalid", "invalid_verdict", "无法识别归档原判定", ["original_verdict"])
    if r["original_verdict"] == "failed":
        _note(r, "failed", "original_failed", "原物理判定失败，不纳入分布", ["original_verdict"])
    if contact.get("contact_audit_passed") is False:
        _note(r, "failed", "contact_failed", "原接触审计失败", ["contact_audit_passed"])
    for side, c in sides.items():
        actual = c["achieved"]
        r[f"{side}_distance_A"] = actual["nearest_distance_A"]
        if actual["migrated"]:
            _note(r, "migrated", "migrated", "实际位点发生迁移，见双侧记录", ["sides"])
        if actual["coordination"] == 0:
            _note(r, "failed", "detached", "至少一端在记录截断半径内无邻居", ["sides"])
    if point:
        original = p["temperature_K"] == source["temperature_K"] and p["delta_mu_eV"] == 0
        r["evidence_scope"] = "as_collected" if original else "frozen_shift"
        r.update({k: point[k] for k in ("G_S", "G_over_G0", "S_uV_per_K")})
        for code in point["reason_codes"]:
            _note(r, None, code, "选中响应点的字段限制，见原响应表", ["response"])
        for flag in point["check_flags"]:
            # A higher-moment warning must not erase a valid G measurement.
            if flag.startswith(("L1_kernel_", "L2_kernel_")):
                kind = None
            else:
                kind = "invalid" if flag.endswith("_invalid") else "failed"
            _note(r, kind, flag, "该点存在未通过或未完成的数值检查，见 checks", ["checks"])
        if r["G_over_G0"] is None and r["S_uV_per_K"] is None:
            _note(r, "missing", "missing_values", "该条件没有可用 G 或 S", METRICS)
        if r["G_over_G0"] is not None and r["G_over_G0"] > 0:
            r["log10_G_over_G0"] = math.log10(r["G_over_G0"])
        elif r["G_over_G0"] is not None:
            _note(r, None, "nonpositive_conductance", "非正电导不取对数", ["log10_G_over_G0"])
        if sides:
            try:
                if "protocol" not in source:
                    source["protocol"], source["unknown_fields"] = protocol(source, p)
                r["mismatch_fields"].extend(source["unknown_fields"])
                r["_key"] = matched_key(source, m)
            except (OSError, SmjError, ValueError, TypeError, KeyError, AttributeError) as exc:
                _note(r, "invalid", getattr(exc, "code", "invalid_protocol"), str(exc), ["protocol"])
    return r


def _conflicts(rows):
    by_spectrum = defaultdict(list)
    for r in rows:
        if r["spectrum_sha256"] and r["_key"]:
            by_spectrum[r["spectrum_sha256"]].append(r)
    for peers in by_spectrum.values():
        if (len({signature(r["_key"]) for r in peers}) > 1 or
                any(len({r[k] for r in peers if r[k] is not None}) > 1 for k in
                    ("value", "protocol_sha256", "geometry_sha256", "molecule_sha256", "backend"))):
            for r in peers:
                _note(r, "invalid", "identity_conflict", "同谱对应冲突的轴值、分子、几何或协议", ["spectrum_sha256"])


def _group(rows, p):
    reference = p.get("reference_source_id")
    refs = [r for r in rows if r["source_id"] == reference and r["_key"]]
    ref = refs[0] if refs else None
    valid_ref = (ref and not ref["_flags"] and not ref["mismatch_fields"]
                 and all(r["_key"] == ref["_key"] for r in refs))
    candidates = defaultdict(list)
    for r in rows:
        key = r["_key"]
        if key and reference:
            if not valid_ref:
                r["mismatch_fields"].append("reference_source_id")
            else:
                r["mismatch_fields"].extend(differences(key, ref["_key"], p.get("contact_tolerance_A")))
                key = ref["_key"]
        if r["mismatch_fields"]:
            r["mismatch_fields"] = sorted(set(r["mismatch_fields"]))
            _note(r, "protocol_mismatch", "protocol_mismatch", "协议、实际接触不匹配或证据不足",
                  r["mismatch_fields"])
        if r["_flags"]:
            continue
        group_key = dict(protocol=key, original_verdict=r["original_verdict"], axis=p["axis"],
                         evidence_scope=r["evidence_scope"], contact_variables=sorted(p.get("contact_variables", [])),
                         temperature_K=p["temperature_K"], delta_mu_eV=p["delta_mu_eV"])
        r["group_id"] = signature(group_key)
        candidates[r["group_id"]].append(r)
    groups = []
    for gid, peers in sorted(candidates.items()):
        seen, accepted = {}, []
        for r in sorted(peers, key=lambda x: (x["source_id"] != reference, x["source_id"], x["member_id"])):
            digest = r["spectrum_sha256"]
            if digest in seen:
                r["duplicate_of"] = seen[digest]
                _note(r, "duplicate", "duplicate", "组内同谱仅计一次", ["spectrum_sha256"])
            else:
                seen[digest] = r["member_id"]
                accepted.append(r)
        first = accepted[0]
        groups.append(dict(group_id=gid, backend=first["backend"], geometry_kind=first["geometry_kind"],
                           original_verdict=first["original_verdict"], evidence_scope=first["evidence_scope"],
                           n=len(accepted),
                           protocol=ref["_key"] if reference else first["_key"],
                           member_ids=[r["member_id"] for r in accepted], **distributions(accepted)))
    return groups


def build_series(path):
    p, members, doc = read_plan(path)
    p.update(quantile_method="linear (h = (n-1)p)", weighting="one per unique spectrum within group",
             distance_matching="common_reference" if "reference_source_id" in p else "exact_strata")
    sources = collect(p, members, doc)
    lookup = {s["source_id"]: s for s in sources}
    rows = [_row(m, lookup[m["source_id"]], p) for m in members]
    _conflicts(rows)
    groups = _group(rows, p)
    issues = []
    for r in rows:
        flags = r.pop("_flags")
        r.pop("_key")
        issues.extend(r.pop("_issues"))
        r["destination"] = next((k for k in FLOW if k in flags), "eligible")
        if "invalid" in flags:
            r.update(status="invalid", G_S=None, **dict.fromkeys(METRICS))
        elif "missing" in flags:
            r["status"] = "unavailable"
        else:
            r["status"] = "partial" if r["reason_codes"] else "ok"
    counts = Counter(r["destination"] for r in rows)
    summary = dict(planned=len(rows), source_count=len(sources), group_count=len(groups),
                   unique_spectra=len({r["spectrum_sha256"] for r in rows if r["spectrum_sha256"]}),
                   flow={k: counts[k] for k in FLOW})
    data = dict(schema="smj.series.v1", tool_version=__version__, parameters=p, units=UNITS.copy(),
                sources=sources, checks=[c for s in sources for c in s["checks"]],
                rows=rows, issues=issues, groups=groups, summary=summary)
    analyze(data)
    verify_inputs(p, sources)
    return data


def successful(data, strict=False):
    flow = data["summary"]["flow"]
    if not flow["eligible"] or flow["invalid"]:
        return False
    analysis = data["summary"].get("analysis")
    if strict and analysis and (analysis["rejected"] or not analysis.get("intervals", 1)
                                or analysis.get("incomplete")):
        return False
    return not strict or all(r["destination"] == "eligible" and not r["reason_codes"] for r in data["rows"])


def _table(path, keys, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, keys, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    with path.open(encoding="utf-8-sig", newline="") as file:
        if sum(1 for _ in csv.DictReader(file)) != len(rows):
            raise ValueError(f"{path.name} 行数校验失败")


def _tables(bundle, data):
    members = [dict(r, reason_codes=";".join(r["reason_codes"]), mismatch_fields=";".join(r["mismatch_fields"]))
               for r in data["rows"]]
    _table(bundle / "members.csv", [
        "member_id", "source_id", "run_dir", "backend", "job_id", "pair_id", "axis", "value", "group_id",
        "chain_status", "original_verdict", "evidence_scope", "geometry_kind", "channel", *UNITS, "status", "destination",
        "duplicate_of", "reason_codes", "mismatch_fields", "protocol_sha256", "geometry_sha256", "spectrum_sha256"
    ], members)
    keys = ["group_id", "backend", "geometry_kind", "original_verdict", "evidence_scope",
            "axis", "temperature_K", "delta_mu_eV", "n"]
    keys.extend(f"{metric}_{stat}" for metric in METRICS for stat in STATS)
    keys.extend(f"{joint}_n" for joint in JOINTS)
    groups = []
    for g in data["groups"]:
        row = dict(g, **{k: data["parameters"][k] for k in ("axis", "temperature_K", "delta_mu_eV")})
        for metric in METRICS:
            stats = g[metric]
            low, high = stats["range"] or (None, None)
            for k, v in dict(stats, min=low, max=high).items():
                if k in STATS:
                    row[f"{metric}_{k}"] = v
        for joint in JOINTS:
            row[f"{joint}_n"] = g[joint]["n"]
        groups.append(row)
    _table(bundle / "groups.csv", keys, groups)
    analysis = data["summary"].get("analysis")
    if analysis:
        name = analysis["product"]
        if name not in ("pairs", "fits", "structure"):
            raise ValueError(f"table_mismatch: 未知系列输出 {name}")
        records = []
        for item in data[name]:
            record = dict(item, reason_codes=";".join(item["reason_codes"]))
            for key, value in record.items():
                if isinstance(value, list):
                    record[key] = json.dumps(value, ensure_ascii=False, allow_nan=False)
            records.append(record)
        _table(bundle / f"{name}.csv", list(records[0]), records)


def export(data, out, *, plot=False):
    target = Path(out).resolve()
    roots = {Path(s["run_dir"]).resolve() for s in data["sources"] if s["run_dir"]}
    for check in data["checks"]:
        roots.update(Path(p).resolve() for p in check.get("endpoints", {}).values())
        roots.update(Path(s["run_dir"]).resolve() for s in check.get("sources", {}).values())
    if any(target.is_relative_to(root) for root in roots):
        raise ValueError(f"--out 不能位于输入运行目录中：{target}")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ValueError(f"--out 必须是新目录或空目录：{target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".smj-series-", dir=target.parent) as temp:
        bundle = Path(temp) / "bundle"
        bundle.mkdir()
        path = dump(bundle / "series.json", data)
        _tables(bundle, data)
        if plot and data["groups"]:
            from .series_plot import plot_series
            plot_series(data, bundle)
        if json.loads(path.read_bytes()) != data:
            raise ValueError("系列结果写入校验失败")
        verify_inputs(data["parameters"], data["sources"])
        verify_checks(data["checks"])
        if target.exists():
            target.rmdir()
        bundle.rename(target)
    return target
