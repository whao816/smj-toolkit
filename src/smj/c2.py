"""C2 evidence bundle: transport, optional PDOS/spin evidence, and traces."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import yaml

from . import __version__
from . import feature_input, feature_tracking
from .analysis import te_header
from .contact_geometry import read_atoms
from .errors import SmjError
from .pdos import PdosError, analyze_pdos
from .response import L0_FLOOR
from .response_input import Archive, verify_files, verify_inputs
from .series_input import _PlanLoader
from .siesta.checks import verify_checks
from .siesta.io import dump, read_json, sha
from .spin_partition import partition_evidence
from .spin_report import build_spin_report

SCHEMA = "smj.c2.v1"
INPUT_SCHEMA = "smj.c2-input.v1"


def _number(value):
    return type(value) in (float, int) and math.isfinite(value)


def _resolve(base, value):
    path = Path(value)
    return path.resolve() if path.is_absolute() else (base / path).resolve()


def read_manifest(path):
    path = Path(path).resolve()
    try:
        doc = yaml.load(path.read_text(encoding="utf-8-sig"), Loader=_PlanLoader)
    except (OSError, yaml.YAMLError) as exc:
        raise ValueError(f"{path}: C2 清单无法读取：{exc}") from exc
    if (not isinstance(doc, dict) or doc.get("schema") != INPUT_SCHEMA
            or not isinstance(doc.get("response"), str) or not isinstance(doc.get("members"), list)
            or not doc["members"]):
        raise ValueError("需要 smj.c2-input.v1、response 和非空 members")
    allowed = {"schema", "response", "response_sha256", "members", "tracking"}
    if set(doc) - allowed:
        raise ValueError(f"C2 清单含未知字段：{sorted(set(doc) - allowed)}")
    if "tracking" in doc:
        tracking = doc["tracking"]
        if (not isinstance(tracking, dict) or set(tracking) - {"features", "series", "kind", "max_shift_ev"}
                or any(not isinstance(tracking.get(k), str) or not tracking[k].strip()
                       for k in ("features", "series"))):
            raise ValueError("tracking 必须提供 features 和 series 文件路径")
    response_path = _resolve(path.parent, doc["response"])
    if not response_path.is_file():
        raise ValueError(f"缺少 response.json：{response_path}")
    response_digest = sha(response_path)
    if doc.get("response_sha256") not in (None, response_digest):
        raise ValueError(f"hash_mismatch: {response_path} 与 response_sha256 不符")
    members = []
    seen = set()
    for i, member in enumerate(doc["members"]):
        if not isinstance(member, dict):
            raise ValueError(f"members[{i}] 必须是对象")
        if set(member) - {"source_id", "run_dir", "groups", "sigma_eV", "pdos_te",
                          "pdos_geometry_sha256", "spin"}:
            raise ValueError(f"members[{i}] 含未知字段")
        if not isinstance(member.get("source_id"), str) or not member["source_id"].strip():
            raise ValueError(f"members[{i}].source_id 必须是字符串")
        if member["source_id"] in seen:
            raise ValueError(f"members[{i}].source_id 重复")
        seen.add(member["source_id"])
        item = dict(member)
        if "run_dir" in item:
            item["run_dir"] = str(_resolve(path.parent, item["run_dir"]))
        if "pdos_te" in item:
            item["pdos_te"] = str(_resolve(path.parent, item["pdos_te"]))
        if "sigma_eV" in item and (not _number(item["sigma_eV"]) or item["sigma_eV"] <= 0):
            raise ValueError(f"members[{i}].sigma_eV 必须为正")
        if "spin" in item and type(item["spin"]) is not bool:
            raise ValueError(f"members[{i}].spin 必须是布尔值")
        members.append(item)
    return {
        "schema": INPUT_SCHEMA, "manifest": str(path), "manifest_sha256": sha(path),
        "response": str(response_path), "response_sha256": response_digest,
        "members": members, "tracking": doc.get("tracking"),
    }


def _spin_points(rows):
    """Compare physical G contributions only within the very same A3 condition."""
    grouped = {}
    for row in rows:
        key = row["temperature_K"], row["delta_mu_eV"]
        grouped.setdefault(key, {})[row["channel"]] = row["G_over_G0"]
    points = []
    for (temp, delta), channels in grouped.items():
        g, up, down = (channels.get(k) for k in ("total", "up", "down"))
        point = dict(temperature_K=temp, delta_mu_eV=delta, P_L0=None,
                     reconstruction="not_assessed", max_abs_error=None)
        if None not in (g, up, down):
            error = abs(g - (up + down))
            if not math.isclose(g, up + down, rel_tol=1e-10, abs_tol=L0_FLOOR):
                raise ValueError("同条件分自旋电导未能重构总电导")
            point.update(reconstruction="passed", max_abs_error=error)
            if up + down > L0_FLOOR:
                point["P_L0"] = (up - down) / (up + down)
        points.append(point)
    return points


def _transport(spectrum, source, rows, points):
    signals = spectrum.signals()
    total = signals["total"]
    checks = []
    if "up" in signals and "down" in signals:
        checks.append({
            "metric": "T_total", "status": "passed",
            "max_abs_error": float(np.max(np.abs(total - (signals["up"] + signals["down"]) / 2))),
        })
        checks.extend(dict(metric="G_over_G0", status=p["reconstruction"], max_abs_error=p["max_abs_error"],
                           temperature_K=p["temperature_K"], delta_mu_eV=p["delta_mu_eV"]) for p in points)
    else:
        checks.append({"metric": "T_total", "status": "not_applicable", "max_abs_error": None})
    return {
        "source_id": source["source_id"], "status": "ok",
        "energy_reference": source.get("energy_reference"),
        "energy_eV": spectrum.energy_eV.tolist(),
        "channels": {key: value.tolist() for key, value in signals.items()},
        "response_rows": rows, "reconstruction": checks,
    }


def _spin(source, spectrum, points):
    signals = spectrum.signals()
    out = {
        "source_id": source["source_id"], "status": "ok",
        "channel_count": spectrum.channels.shape[1],
        "energy_eV": spectrum.energy_eV.tolist(),
        "channels": {key: value.tolist() for key, value in signals.items()},
        "total_reconstruction": {"status": "not_applicable"},
        "polarization": {"P_EF": None, "P_L0": None},
        "polarization_by_condition": points,
        "partition": None, "partition_status": "not_available",
        "localized_spin_claim": None, "findings": [],
    }
    if "up" not in signals or "down" not in signals:
        out["status"] = "partial"
        out["total_reconstruction"] = {"status": "not_applicable"}
    else:
        total = signals["total"]
        err = float(np.max(np.abs(total - (signals["up"] + signals["down"]) / 2)))
        out["total_reconstruction"] = {
            "status": "passed" if err <= 1e-12 else "failed", "max_abs_error": err,
        }
        plus = float(np.interp(0., spectrum.energy_eV, signals["up"]))
        minus = float(np.interp(0., spectrum.energy_eV, signals["down"]))
        out["polarization"]["P_EF"] = (plus - minus) / (plus + minus) if plus + minus > 2 * L0_FLOOR else None
        out["polarization"]["P_L0"] = next((p["P_L0"] for p in points
                                            if p["temperature_K"] == source["temperature_K"]
                                            and p["delta_mu_eV"] == 0.), None)
    if source["backend"] != "aitranss":
        return out  # Never borrow AIMS sidecars for a TBtrans spectrum.
    try:
        report = build_spin_report(source["run_dir"], temperature=source.get("temperature_K"))
        out["spin_report"] = report
        out["findings"] = report.get("findings", [])
        if report.get("partition") is not None:
            # Recompute from atom moments. A saved summary/boolean alone cannot
            # support a local-spin interpretation, even when its bytes are stable.
            report["partition"] = None
            scf = Path(source["run_dir"]) / "aims_scf"
            raw = json.loads((scf / "spin_partition.json").read_bytes())
            atoms = read_atoms(scf / "geometry.in")
            moments = raw.get("atom_moments", [])
            if not atoms or len(moments) != len(atoms) or any(
                    not isinstance(m, dict) or type(m.get("index")) is not int
                    or not 1 <= m["index"] <= len(atoms)
                    or atoms[m["index"] - 1].element != m.get("element") for m in moments):
                return out
            raw.pop("localized_antiparallel", None)
            partition = partition_evidence(raw)
            if partition.get("localized_antiparallel") is None:
                return out
            out["partition"] = report["partition"] = partition
            out["partition_status"] = "ok"
            localized = partition["localized_antiparallel"]
            if localized is True:
                out["localized_spin_claim"] = "localized_antiparallel_supported"
            elif localized is False:
                out["localized_spin_claim"] = "localized_antiparallel_not_supported"
    except (OSError, ValueError, TypeError, KeyError) as exc:
        out["spin_report_error"] = str(exc)
    return out


def _sidecars(source, member):
    """Snapshot additional SCF inputs, including available collection receipts."""
    if source["backend"] != "aitranss":
        return []
    archive = Archive(source["run_dir"])
    root = archive.root
    stage = read_json(root / "state.json")["stages"].get("aims_scf", {})
    names = ["geometry.in"] if member.get("groups") or member.get("spin", True) else []
    if member.get("groups"):
        names.extend(("basis-indices.out", "mos.aims", "alpha.aims", "beta.aims", "aims.out"))
    if member.get("spin", True):
        names.extend(("spin_partition.json", "input_summary.json"))
        if (root / "review.json").is_file():
            archive.record_file("review.json")
    for name in names:
        rel = f"aims_scf/{name}"
        if (root / rel).is_file():
            archive.record_file(rel, stage.get("inputs_sha256", {}), stage.get("outputs_sha256", {}))
    return [dict(item, source_id=source["source_id"], run_dir=str(root),
                 collected=stage.get("status") == "collected" and item["path"].startswith("aims_scf/")
                 and item["path"] not in archive.info["missing_digests"])
            for item in archive.info["files"]]


def _pdos(source, member, spectrum):
    base = {
        "source_id": source["source_id"], "status": "unavailable",
        "groups": [], "grid_eV": None, "sigma_eV": member.get("sigma_eV", .1),
        "energy_reference": source.get("energy_reference"),
        "projection": {
            "normalization": "sum_c_squared_per_state",
            "overlap_matrix_correction": False,
            "note": "NAO 系数平方归一；不使用 omat.aims，绝对量不作严格 Mulliken 布居",
        },
    }
    if not member.get("groups"):
        base["status"] = "not_requested"
        return base, None
    if source["backend"] != "aitranss":
        return base, ("pdos_unsupported_backend", "不能用 AIMS 轨道投影解释 TBtrans 谱")
    root = Path(source["run_dir"]).resolve()
    te = Path(member.get("pdos_te") or root / source.get("spectrum_file", "aitranss_te/TE.dat")).resolve()
    if not te.is_relative_to(root) or not te.is_file():
        return base, ("pdos_missing_te", "PDOS 的 TE.dat 不在同一运行目录或不存在")
    geometry = root / "aims_scf/geometry.in"
    expected_geometry = member.get("pdos_geometry_sha256")
    if not geometry.is_file() or (expected_geometry and sha(geometry) != expected_geometry):
        return base, ("pdos_geometry_mismatch", "PDOS 几何摘要与清单不符")
    if source.get("geometry_sha256") and geometry.is_file() and sha(geometry) != source["geometry_sha256"]:
        return base, ("pdos_geometry_mismatch", "PDOS 几何摘要与 response 来源不符")
    primary = root / source["spectrum_file"]
    if te != primary.resolve():
        reference, alternate = te_header(primary), te_header(te)
        if (alternate.get("bias_V", 0.) != 0. or not _number(reference.get("efermi_Ha"))
                or not _number(alternate.get("efermi_Ha"))
                or not math.isclose(reference["efermi_Ha"], alternate["efermi_Ha"], rel_tol=0., abs_tol=1e-9)):
            return base, ("pdos_energy_reference_mismatch", "PDOS 与主谱必须有一致的绝对费米能和零偏压")
    try:
        result = analyze_pdos(root, groups=member["groups"], sigma_ev=member.get("sigma_eV", .1), te=te)
    except PdosError as exc:
        text = str(exc)
        code = "pdos_missing_vectors" if ("本征向量" in text or "系数" in text or "截断" in text) else "pdos_invalid"
        return base, (code, text)
    if result["natoms"] != len(read_atoms(geometry)):
        return base, ("pdos_geometry_mismatch", "PDOS 基组映射的原子数与 SCF 几何不符")
    grid = np.asarray(result["grid_eV"], dtype=float)
    if grid.shape != spectrum.energy_eV.shape or not np.allclose(grid, spectrum.energy_eV, rtol=0, atol=1e-9):
        return base, ("pdos_energy_reference_mismatch", "PDOS 与输运谱的 E−E_F 网格不一致")
    base.update(status="ok", groups=result["groups"], grid_eV=result["grid_eV"],
                sigma_eV=result["sigma_eV"], channels=result["channels"],
                notes=result["notes"], files={"te": str(te), "te_sha256": sha(te)})
    return base, None


def build_evidence(path):
    manifest = read_manifest(path)
    requested = {m["source_id"] for m in manifest["members"]}
    replay = {"parameters": {}}
    bound = {s["source_id"]: (s, spectrum, points, codes)
             for s, spectrum, points, _, codes in feature_input.bind(
                 replay, manifest["response"], manifest["response_sha256"], None, source_ids=requested)}
    data = {
        "schema": SCHEMA, "tool_version": __version__,
        "parameters": {k: v for k, v in manifest.items() if k != "members"},
        "sources": [], "rows": [], "transport": [], "pdos": [], "spin": [],
        "traces": [], "issues": [i for i in replay["issues"] if i["source_id"] in requested],
        "sidecars": [], "checks": [c for c in replay["checks"] if c["source_id"] in requested],
    }
    for key in ("checks", "checks_sha256"):
        if key in replay["parameters"]:
            data["parameters"][key] = replay["parameters"][key]
    for member in manifest["members"]:
        sid = member["source_id"]
        if sid not in bound:
            data["issues"].append({"source_id": sid, "code": "unknown_source",
                                   "fields": ["source_id"], "reason": "response 中不存在该来源"})
            continue
        source, spectrum, transport_rows, codes = bound[sid]
        if member.get("run_dir") and Path(member["run_dir"]).resolve() != Path(source["run_dir"]).resolve():
            data["issues"].append({"source_id": sid, "code": "identity_conflict",
                                   "fields": ["run_dir"], "reason": "清单 run_dir 与 response 来源不符"})
            continue
        row = {
            "source_id": sid, "job_id": source.get("job_id"), "backend": source.get("backend"),
            "original_verdict": source.get("original_verdict"), "status": "ok", "reason_codes": [],
            "geometry_sha256": source.get("geometry_sha256"), "spectrum_sha256": source.get("spectrum_sha256"),
        }
        data["rows"].append(row)
        if spectrum is None:
            row.update(status="invalid", reason_codes=codes, original_verdict=None)
            continue
        data["sources"].append(source)
        try:
            points = _spin_points(transport_rows) if "up" in spectrum.signals() else []
            transport = _transport(spectrum, source, transport_rows, points)
            data["sidecars"].extend(_sidecars(source, member))
            pdos, pdos_error = _pdos(source, member, spectrum)
            spin = _spin(source, spectrum, points) if member.get("spin", True) else {
                "source_id": sid, "status": "not_requested", "channel_count": spectrum.channels.shape[1],
            }
            data["transport"].append(transport)
            data["pdos"].append(pdos)
            data["spin"].append(spin)
            if pdos_error:
                code, reason = pdos_error
                row["status"] = "partial"
                row["reason_codes"].append(code)
                data["issues"].append({"source_id": sid, "code": code,
                                       "fields": ["pdos"], "reason": reason, "missing_files": []})
            if spin.get("partition_status") == "not_available":
                file = "aims_scf/spin_partition.json"
                present = any(item["source_id"] == sid and item["path"] == file for item in data["sidecars"])
                code = "spin_partition_incomplete" if present else "spin_partition_missing"
                row["status"] = "partial"
                row["reason_codes"].append(code)
                data["issues"].append({"source_id": sid, "code": code,
                                       "fields": ["partition"], "reason": "缺少与几何一致的完整分子 Hirshfeld 分区，不能定位局域自旋",
                                       "missing_files": [] if present else [file]})
        except (OSError, SmjError, ValueError, TypeError, KeyError) as exc:
            row["status"] = "invalid"
            code = getattr(exc, "code", "invalid_input")
            row["reason_codes"].append(code)
            data["issues"].append({"source_id": sid, "code": code,
                                   "fields": ["transport"], "reason": str(exc), "missing_files": []})
    tracking = manifest.get("tracking")
    if tracking:
        try:
            features = _resolve(Path(manifest["manifest"]).parent, tracking["features"])
            series = _resolve(Path(manifest["manifest"]).parent, tracking["series"])
            trace = feature_tracking.build_tracking(features, series, kind=tracking.get("kind", "dip"),
                                                     max_shift_ev=tracking.get("max_shift_ev", .1))
            if read_json(series)["parameters"]["response_sha256"] != manifest["response_sha256"]:
                raise ValueError("tracking 与 C2 引用了不同的响应")
            data["traces"].append(trace)
        except (OSError, SmjError, ValueError, TypeError, KeyError) as exc:
            data["issues"].append({"code": "tracking_invalid", "fields": ["tracking"],
                                   "reason": str(exc), "missing_files": []})
    data["summary"] = {
        "source_count": len(data["rows"]),
        "ok_sources": sum(r["status"] == "ok" for r in data["rows"]),
        "partial_sources": sum(r["status"] == "partial" for r in data["rows"]),
        "invalid_sources": sum(r["status"] == "invalid" for r in data["rows"]),
        "pdos_ok": sum(p["status"] == "ok" for p in data["pdos"]),
        "spin_partition_ok": sum(s.get("partition_status") == "ok" for s in data["spin"]),
        "trace_count": len(data["traces"]),
    }
    return data


def successful(data, strict=False):
    if (not data["rows"] or any(r["status"] == "invalid" for r in data["rows"])
            or any(i["code"] in ("unknown_source", "identity_conflict", "tracking_invalid")
                   for i in data["issues"])):
        return False
    if not strict:
        return True
    return (all(r["status"] == "ok" for r in data["rows"])
            and all(r["status"] == "ok" or r["reason_codes"] == ["zero_temperature"]
                    for t in data["transport"] for r in t["response_rows"])
            and not any(c["status"] in ("failed", "invalid") or (c["requested"] and c["status"] != "passed")
                        for c in data["checks"])
            and all(p["status"] in ("ok", "not_requested") for p in data["pdos"])
            and all(s.get("partition_status") in ("ok", "not_available", None) for s in data["spin"])
            and all(feature_tracking.successful(t, True) for t in data["traces"]))


def verify_evidence(data):
    """Recheck bound inputs immediately before publication."""
    verify_inputs(data["parameters"], data["sources"])
    verify_checks(data["checks"], {s["source_id"] for s in data["sources"]})
    for item in data["sidecars"]:
        verify_files(Path(item["run_dir"]), [item])
    for trace in data["traces"]:
        for key in ("features", "series"):
            if sha(trace["parameters"][key]) != trace["parameters"][key + "_sha256"]:
                raise ValueError(f"hash_mismatch: {key} 在分析期间发生变化")
    for pdos in data["pdos"]:
        files = pdos.get("files") or {}
        if files.get("te") and files.get("te_sha256") and sha(files["te"]) != files["te_sha256"]:
            raise ValueError(f"hash_mismatch: {files['te']} 在分析期间发生变化")


def _table(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    if not keys:
        keys = ["source_id", "status", "reason_codes"]
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, keys, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, (list, dict)) else v
                             for k, v in row.items()})


def export_evidence(data, out, *, plot=False):
    verify_evidence(data)
    target = Path(out).resolve()
    roots = {Path(s["run_dir"]).resolve() for s in data["sources"] if s.get("run_dir")}
    if any(target.is_relative_to(root) for root in roots) or any(
            (p / "state.json").is_file() for p in target.parents):
        raise ValueError(f"--out 不能位于输入运行目录中：{target}")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ValueError(f"--out 必须是新目录或空目录：{target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".smj-c2-", dir=target.parent) as temp:
        bundle = Path(temp) / "bundle"
        bundle.mkdir()
        dump(bundle / "c2.json", data)
        _table(bundle / "transport.csv", data["transport"])
        _table(bundle / "pdos.csv", data["pdos"])
        _table(bundle / "spin.csv", data["spin"])
        _table(bundle / "rows.csv", data["rows"])
        if plot and data["transport"]:
            from .c2_plot import plot_evidence
            plot_evidence(data, bundle)
        if json.loads((bundle / "c2.json").read_text(encoding="utf-8")) != data:
            raise ValueError("c2.json 写入校验失败")
        verify_evidence(data)
        if target.exists():
            target.rmdir()
        bundle.rename(target)
    return target
