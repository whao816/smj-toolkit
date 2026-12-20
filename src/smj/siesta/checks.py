"""Read-only numerical evidence for one collected TranSIESTA run."""
from __future__ import annotations

import math
from pathlib import Path

import yaml

from ..errors import DependencyMissing, SmjError
from ..junction.criteria import (MAX_FERMI_MOMENT_KBT, MIN_QUADRATURE_RATIO,
                                 MIN_THERMAL_COVERAGE)
from . import kconv, thickness_compare
from .io import read_json, sha


LABELS = {
    "screening": "电极屏蔽",
    "kconv": "器件/电极横向 k",
    "tbtrans_kconv": "仅 TBtrans 横向 k",
    "joint_kconv": "器件/电极与 TBtrans 联合加密",
    "thickness": "固定接触器件厚度",
    "thermal_window": "费米能窗覆盖",
    "fermi_quadrature": "费米权重求积",
}
_PATHS = {"kconv": ("refined",), "thickness": ("reference", "variant")}


def load_requests(path):
    """Resolve paths against the list, not the CLI cwd or a guessed run name."""
    path = Path(path).resolve()
    try:
        doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise ValueError(f"checks: {path}: {exc}") from exc
    if (not isinstance(doc, dict) or set(doc) != {"schema", "checks"}
            or doc["schema"] != "smj.checks-input.v1" or not isinstance(doc["checks"], list)):
        raise ValueError("checks: expected smj.checks-input.v1 with a checks list")
    entries = []
    for i, item in enumerate(doc["checks"]):
        axis = item.get("axis") if isinstance(item, dict) else None
        if not isinstance(axis, str) or axis not in _PATHS:
            raise ValueError(f"checks[{i}]: expected kconv or thickness")
        keys = (*_PATHS[axis], "file")
        tol = item.get("tolerance", .01)
        if (set(item) - {"axis", "tolerance", *keys}
                or any(not isinstance(item.get(k), str) or not item[k].strip() for k in keys)
                or type(tol) not in (float, int) or not math.isfinite(tol) or tol <= 0):
            raise ValueError(f"checks[{i}]: {axis} requires {keys} and optional positive tolerance")
        paths = {k: (path.parent / item[k]).resolve() for k in keys}
        entries.append(dict(axis=axis, tolerance=tol, **paths))
    return entries


def _row(axis, status, *, metric="G_over_G0", observed=None, tolerance=None,
         requested=False, reason=None, **evidence):
    return dict(axis=axis, metric=metric, status=status, observed=observed,
                tolerance=tolerance, requested=requested, reason=reason, **evidence)


def _valid(value):
    return type(value) in (int, float) and math.isfinite(value)


def local_checks(scf, result):
    """Use the same G-only thresholds as spectrum.conductance, not higher moments."""
    screening = (scf or {}).get("screening")
    screening = screening if isinstance(screening, dict) else {}
    status = screening.get("status")
    if status not in ("passed", "failed"):
        status = "not_assessed"
    sides = screening.get("sides") or {}
    deviations = [side.get(key) for side in sides.values()
                  for key in ("outermost_delta_e", "second_outermost_delta_e")]
    observed = None
    if len(deviations) == 4 and all(_valid(v) for v in deviations):
        observed = {"max_abs_outer_delta_e": max(map(abs, deviations)),
                    "electrode_layer_spread_e": screening.get("electrode_layer_spread_e")}
    rows = [_row("screening", status, metric="electrode_charge_e",
                 observed=observed, tolerance=screening.get("tolerance_e"),
                 reason=screening.get("reason"))]
    result = result or {}
    window, quad = result.get("thermal_window"), result.get("fermi_quadrature")
    coverage = window.get("coverage") if isinstance(window, dict) else None
    if window is None:
        status = "not_assessed"
    elif not _valid(coverage) or not 0 <= coverage <= 1:
        status = "invalid"
    else:
        status = "passed" if coverage >= MIN_THERMAL_COVERAGE else "failed"
    rows.append(_row("thermal_window", status, observed=coverage if _valid(coverage) else None,
                     reason=("未记录热窗口覆盖率" if window is None else
                             "热窗口覆盖率非法" if status == "invalid" else None),
                     tolerance={"minimum": MIN_THERMAL_COVERAGE}))
    limit = 1 - MIN_QUADRATURE_RATIO
    observed = None
    if quad is None:
        status = "not_assessed"
    elif not isinstance(quad, dict) or not all(_valid(quad.get(k)) for k in ("ratio", "first_moment_kbt")):
        status = "invalid"
    else:
        observed = {k: quad[k] for k in ("ratio", "first_moment_kbt")}
        passed = (abs(quad["ratio"] - 1) <= limit
                  and abs(quad["first_moment_kbt"]) <= MAX_FERMI_MOMENT_KBT)
        status = "passed" if passed else "failed"
    rows.append(_row("fermi_quadrature", status, observed=observed,
                     reason=("未记录费米权重求积" if quad is None else
                             "权重比或一阶矩无效" if status == "invalid" else None),
                     tolerance={"abs_ratio_minus_one": limit,
                                "abs_first_moment_kbt": MAX_FERMI_MOMENT_KBT}))
    return rows


def comparison_source(root):
    """Bind comparisons to collected files, including the other endpoint."""
    path = root / "state.json"
    for required in (path, root / "run_spec.json"):
        if not required.is_file():
            raise FileNotFoundError(required)
    from ..response_input import checked_config
    checked_config(read_json(root / "run_spec.json"))
    stages = read_json(path)["stages"]
    files = {}
    for stage, names in (("siesta_junction_relax", ("final_geometry.json",)),
                         ("tbtrans_te", ("spectrum.json", "transmission.tsv")),
                         ("junction_analyze", ("results.json",))):
        receipt = stages[stage]
        if receipt["status"] != "collected":
            raise ValueError(f"{root}: {stage} not collected")
        for name in names:
            file = root / stage / name
            files[name] = sha(file)
            recorded = [v for k, v in receipt["outputs_sha256"].items() if Path(k).name == name]
            if recorded != [files[name]]:
                raise ValueError(f"{file}: hash_mismatch")
    inputs = stages["junction_analyze"]["inputs_sha256"]
    for name in ("spectrum.json", "transmission.tsv"):
        digests = [v for k, v in inputs.items() if k.replace("\\", "/").split("/")[-1] == name]
        if digests != [files[name]]:
            raise ValueError(f"{root}: junction_analyze input missing or inconsistent: {name}")
    result = read_json(root / "junction_analyze/results.json")
    if (files["final_geometry.json"] != result["upstream_sha256"]["siesta_junction_relax/final_geometry.json"]
            or files["spectrum.json"] != result["spectrum_sha256"]
            or files["transmission.tsv"] != result["source_files"]["transmission.tsv"]):
        raise ValueError(f"{root}: inconsistent geometry or spectrum digests")
    return dict(run_dir=str(root), job_id=stages["tbtrans_te"].get("job_id"),
                run_spec_sha256=sha(root / "run_spec.json"), files=files)


def _comparison(entry, requested):
    path, axis = entry["file"], entry["axis"]
    info = dict(requested=requested, file=str(path), tolerance=entry["tolerance"],
                endpoints={k: str(entry[k]) for k in _PATHS[axis]})
    try:
        info["evidence_sha256"] = sha(path)
        if axis == "thickness":
            ref, var = entry["reference"], entry["variant"]
            info["sources"] = {"reference": comparison_source(ref), "variant": comparison_source(var)}
            data = thickness_compare.verified(path, ref, var, tolerance=entry["tolerance"])
            change = data["relative_change"]
            info["layers"] = [data[k]["layers"] for k in ("reference", "variant")]
            info["screening_passed"] = data["screening_passed"]
            info["conductance_agrees"] = data["conductance_agrees"]
            info["temperature_K"] = data["reference"]["temperature_K"]
            info["grids"] = {k: data[k]["grids"] for k in ("reference", "variant")}
        else:
            info["sources"] = {"refined": comparison_source(entry["refined"])}
            data = kconv.verified(path, entry["refined"])
            meshes = data["refined_meshes"]
            if "tbtrans" in meshes:
                axis = "tbtrans_kconv" if len(meshes) == 1 else "joint_kconv"
            info["meshes"] = meshes
            if requested and data["tolerance"] != entry["tolerance"]:
                raise ValueError("kconv tolerance mismatch")
            info["tolerance"] = data["tolerance"]
            info["sources"] = {"base": comparison_source(Path(data["base"]["run"])), **info["sources"]}
            info["grids"] = {k: data[k]["grids"] for k in ("base", "refined")}
            info["temperature_K"] = data["refined"]["identity"]["temperature_K"]
            change = data["metrics"]["G_over_G0"]["relative_change"]
        if change is not None and not _valid(change):
            raise ValueError("non-finite conductance change")
        if sha(path) != info["evidence_sha256"]:
            raise ValueError("comparison changed during verification")
        status = "passed" if data["passed"] else "failed"
        return _row(axis, status, observed=change, **info), data
    except (FileNotFoundError, DependencyMissing) as exc:
        return _row(axis, "not_assessed", reason=str(exc), **info), None
    except (SmjError, OSError, ValueError, TypeError, KeyError, IndexError, AttributeError, OverflowError) as exc:
        if isinstance(exc.__cause__, FileNotFoundError):
            return _row(axis, "not_assessed", reason=str(exc), **info), None
        return _row(axis, "invalid", reason=str(exc), **info), None


def verify_checks(checks, ids=None):
    """Recheck comparison files and both endpoints before offline delivery."""
    checked = {}
    for c in checks:
        if ids is not None and c["source_id"] not in ids:
            continue
        if c.get("file") and Path(c["file"]).is_absolute() and c.get("evidence_sha256"):
            if not Path(c["file"]).is_file() or sha(c["file"]) != c["evidence_sha256"]:
                raise ValueError(f"hash_mismatch: {c['file']} 在分析期间发生变化")
        for endpoint in c.get("sources", {}).values():
            root = Path(endpoint["run_dir"])
            if root not in checked:
                try:
                    checked[root] = comparison_source(root)
                except (SmjError, ValueError, OSError, KeyError, TypeError) as exc:
                    raise ValueError(f"hash_mismatch: {root} 检查端点失效：{exc}") from exc
            if checked[root] != endpoint:
                raise ValueError(f"hash_mismatch: {root} 检查端点在分析期间发生变化")


def collect(run_dir, scf, result, checks=None, *, requests=None):
    """Return independent rows plus the legacy kconv detail, without side effects."""
    root = Path(run_dir).resolve()
    rows = local_checks(scf, result)
    if requests is not None:
        # A multi-run response passes only the validated entries for this endpoint.
        entries = requests
    elif checks is None:
        path = root / "kconv.json"
        entries = [dict(axis="kconv", refined=root, file=path, tolerance=None)] if path.is_file() else []
    else:
        entries = load_requests(checks)
    applicable = [e for e in entries if any(e[k] == root for k in _PATHS[e["axis"]])]
    if entries and not applicable:
        for e in entries:
            rows.append(_row(e["axis"], "invalid", requested=True, file=str(e["file"]),
                             reason="清单没有指向当前目录的检查（k 点仅限加密端）"))
    legacy = None
    for entry in applicable:
        row, data = _comparison(entry, checks is not None or requests is not None)
        if data and not result:
            row.update(status="invalid", reason="当前输运结果未通过阶段核验")
        elif data and entry["axis"] == "kconv":
            # Keep backwards-compatible detail, never discard a failed row.
            if not legacy or not data["passed"]:
                legacy = data
        rows.append(row)
    for axis in ("kconv", "tbtrans_kconv", "thickness"):
        if not any(row["axis"] == axis for row in rows):
            rows.append(_row(axis, "not_assessed", reason="未提供此轴的独立证据"))
    return rows, legacy
