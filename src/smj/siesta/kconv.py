"""Transverse k-point convergence for TranSIESTA junction runs.

The comparison is deliberately narrow: it reads the *collected* transport
result of two runs (``junction_analyze/results.json``) and asks whether the
linear-response conductance changed by less than a caller-supplied tolerance.
It does not pretend that agreement between two k meshes is a proof of
convergence; the report keeps that scope statement.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any, Mapping

SCHEMA = "smj.siesta-kconv.v1"
DEFAULT_TOLERANCE = 0.01


def _results_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.is_file():
        if candidate.name != "results.json":
            raise ValueError("expected junction_analyze/results.json, got %s" % candidate)
        return candidate
    for child in (candidate / "junction_analyze" / "results.json",
                  candidate / "results.json"):
        if child.is_file():
            return child
    raise ValueError("no junction_analyze/results.json under %s" % candidate)


def load_run(path: str | Path) -> dict[str, Any]:
    """Load the transport scalars needed for a k-mesh comparison."""
    source = _results_path(path).resolve()
    result_bytes = source.read_bytes()
    data = json.loads(result_bytes)
    if not isinstance(data, dict):
        raise ValueError(f"{source}: invalid results")
    missing = [key for key in ("G_over_G0", "G_S", "fermi_eV") if key not in data]
    if missing:
        raise ValueError("%s is missing %s" % (source, ", ".join(missing)))
    root = source.parent.parent
    try:
        if data["backend"] != "transiesta" or not all(math.isfinite(float(data[k]))
                for k in ("G_over_G0", "G_S", "fermi_eV", "temperature_K", "smearing_eV")):
            raise ValueError("invalid TranSIESTA scalars")
        spec = json.loads((root / "run_spec.json").read_bytes())
        cfg = spec["config"]
        settings = dict(cfg["siesta"])
        raw = (root / "tbtrans_te/spectrum.json").read_bytes()
        if hashlib.sha256(raw).hexdigest() != data["spectrum_sha256"]:
            raise ValueError("spectrum hash mismatch")
        grids = {"device": settings.pop("device_kgrid"), "tbtrans": json.loads(raw)["kgrid"]}
        if settings.pop("tbtrans_kgrid", grids["tbtrans"]) != grids["tbtrans"]:
            raise ValueError("TBtrans grid mismatch")
        grids["electrode"] = settings.pop("electrode_kgrid")
        for grid in grids.values():
            if len(grid) != 3 or any(type(n) is not int or n < 1 for n in grid):
                raise ValueError("invalid k mesh")
        for key in ("electrode_reuse", "reuse_relax_from", "reuse_scf_from", "fixed_geometry_from"):
            settings.pop(key, None)
        identity = {
            "molecule": spec["molecule"]["sha256"],
            "geometry": data["upstream_sha256"]["siesta_junction_relax/final_geometry.json"],
            "electrode": cfg["electrode"], "siesta": settings,
            "transport": cfg["transport"], "temperature_K": data["temperature_K"],
            "spin": data["spin"], "smearing_eV": data["smearing_eV"],
        }
        if not identity["geometry"] or not identity["molecule"]:
            raise ValueError("missing structure identity")
    except FileNotFoundError:
        raise
    except (KeyError, TypeError, OSError, AttributeError) as exc:
        raise ValueError(f"{source}: incomplete k mesh evidence: {exc}") from exc
    return {
        "results_sha256": hashlib.sha256(result_bytes).hexdigest(),
        "identity": identity, "grids": grids,
        "path": str(source),
        "run": str(source.parent.parent),
        "name": source.parent.parent.name,
        "G_over_G0": float(data["G_over_G0"]),
        "G_S": float(data["G_S"]),
        "fermi_eV": float(data["fermi_eV"]),
        "physical_verdict": data.get("physical_verdict"),
    }


def _relative_change(base: float, refined: float) -> float | None:
    if base == 0.0:
        return None
    return (refined - base) / base


def compare(base: str | Path, refined: str | Path,
            tolerance: float = DEFAULT_TOLERANCE) -> dict[str, Any]:
    """Compare two collected runs; ``passed`` means |ΔG/G| <= tolerance."""
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be positive")
    left = load_run(base)
    right = load_run(refined)
    if left["path"] == right["path"] or left["identity"] != right["identity"]:
        raise ValueError("need distinct runs of the same junction and protocol")
    changed = []
    for key, grid in left["grids"].items():
        other = right["grids"][key]
        if grid[2] != other[2] or any(a > b for a, b in zip(grid, other)):
            raise ValueError("expected transverse refinement without coarsening")
        if grid != other:
            changed.append(key)
    if not changed:
        raise ValueError("identical k meshes")
    relative = _relative_change(left["G_over_G0"], right["G_over_G0"])
    passed = relative is not None and abs(relative) <= tolerance
    return {
        "schema": SCHEMA, "refined_meshes": changed,
        "base": left,
        "refined": right,
        "tolerance": tolerance,
        "metrics": {
            "G_over_G0": {
                "base": left["G_over_G0"],
                "refined": right["G_over_G0"],
                "relative_change": relative,
                "passed": passed,
            },
            "fermi_eV": {
                "base": left["fermi_eV"],
                "refined": right["fermi_eV"],
                "delta_eV": right["fermi_eV"] - left["fermi_eV"],
            },
        },
        "passed": passed,
        "scope": (
            "two transverse k meshes agree within tolerance; this is a "
            "numerical convergence check, not evidence of experimental validity"
            if passed else
            "two transverse k meshes differ beyond tolerance; this is a "
            "numerical convergence check, not evidence of experimental validity"
        ),
    }


def verified(path, run_dir):
    """Recompute even legacy v1 comparisons and bind them to the refined run."""
    try:
        saved = json.loads(Path(path).read_bytes())
        current = _results_path(run_dir).resolve()
        refined = Path(saved["refined"]["path"])
        base = Path(saved["base"]["path"])
        if not refined.is_absolute() and not refined.exists():
            for parent in current.parents:
                if (parent / refined).resolve() == current:
                    refined, base = parent / refined, parent / base
                    break
        if saved["schema"] != SCHEMA or refined.resolve() != current:
            raise ValueError("foreign kconv evidence")
        if type(saved["tolerance"]) not in (int, float):
            raise ValueError("invalid kconv tolerance")
        if not base.is_file():
            raise FileNotFoundError(base)
        fresh = compare(base, current, float(saved["tolerance"]))
        for side in ("base", "refined"):
            for key in ("name", "G_over_G0", "G_S", "fermi_eV", "results_sha256", "grids", "identity"):
                if key in ("results_sha256", "grids", "identity") and key not in saved[side]:
                    continue  # legacy v1 had only scalar snapshots
                if saved[side][key] != fresh[side][key]:
                    raise ValueError("stale kconv evidence")
        if (saved["passed"] is not fresh["passed"] or saved["metrics"] != fresh["metrics"]
                or saved.get("refined_meshes", fresh["refined_meshes"]) != fresh["refined_meshes"]):
            raise ValueError("inconsistent kconv verdict")
        return fresh
    except FileNotFoundError:
        raise
    except (KeyError, TypeError, AttributeError, OSError) as exc:
        raise ValueError(f"invalid kconv evidence: {exc}") from exc


def render_markdown(payload: Mapping[str, Any]) -> str:
    """Render a compact Markdown table for the validation record."""
    left = payload["base"]
    right = payload["refined"]
    metric = payload["metrics"]["G_over_G0"]
    rel = metric["relative_change"]
    rel_text = "n/a" if rel is None else "%+.3f%%" % (100.0 * rel)
    delta_ef = payload["metrics"]["fermi_eV"]["delta_eV"]
    verdict = "passed" if payload["passed"] else "failed"
    return "\n".join([
        "加密网格 " + ", ".join(payload["refined_meshes"]), "",
        "| k 网格对比 | G/G0 | G/S | E_F/eV |",
        "| --- | ---: | ---: | ---: |",
        "| %s | %.6e | %.6e | %.9f |" % (
            left.get("name", left["run"]), left["G_over_G0"], left["G_S"], left["fermi_eV"]),
        "| %s | %.6e | %.6e | %.9f |" % (
            right.get("name", right["run"]), right["G_over_G0"], right["G_S"], right["fermi_eV"]),
        "",
        "相对变化：%s；容差：%.2f%%；判定：**%s**。" % (
            rel_text, 100.0 * payload["tolerance"], verdict),
        "E_F 偏移：%+.6f eV。" % delta_ef,
        "",
        "> %s" % payload["scope"],
    ])
