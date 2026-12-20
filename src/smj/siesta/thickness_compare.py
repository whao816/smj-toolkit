"""Compare a frozen-contact thickness variant against its transport reference."""
from __future__ import annotations

import math
from pathlib import Path
import re

import numpy as np

from .io import convergence, read_json, sha, verify_files
from .kconv import load_run
from .spectrum import _raw_files, conductance, normalize_spectra
from .thickness import resize_device


def _common_fdf(folder):
    text = (folder / "transiesta.fdf").read_text(encoding="utf-8")
    text = re.sub(r"(?ms)^%block (LatticeVectors|AtomicCoordinatesAndAtomicSpecies)\n"
                  r".*?^%endblock \1\n", "", text)
    text = re.sub(r"(?m)^(NumberOfAtoms|elec-pos) \d+$", r"\1", text)
    # A tilted device cell needs an explicit choice of the same reference
    # plane. Only remove this line when the run actually confirmed that plane.
    log = (folder / "siesta.out").read_text(encoding="utf-8", errors="replace")
    convergence(log, open_system=True)
    plane = re.search(r"Fixing Hartree potential at cell boundary\s*=\s*(\S+)", log)
    if plane:
        text = text.replace(f"TS.Hartree.Fix {plane[1]}\n", "")
    return text, plane[1] if plane else None


def _load(path):
    summary = load_run(path)
    root = Path(summary["run"])
    lead, geom, scf, tbt = (root / name for name in
                            ("siesta_electrode", "siesta_junction_relax", "transiesta_scf", "tbtrans_te"))
    spec = read_json(tbt / "spectrum.json")
    inputs = read_json(tbt / "tbtrans-input.json")
    contacts = read_json(geom / "contacts.json")
    saved = read_json(root / "junction_analyze/results.json")
    result = read_json(scf / "scf.json")
    electrode = read_json(lead / "electrode.json")
    for directory, record in ((lead, electrode), (scf, result), (tbt, inputs), (tbt, spec)):
        verify_files(directory, record)
    files = ("siesta_electrode/electrode.json", "siesta_junction_relax/final_geometry.json",
             "siesta_junction_relax/contacts.json", "transiesta_scf/scf.json")
    upstream = {name: sha(root / name) for name in files}
    identity = summary["identity"]
    # Before grids were embedded in thickness v1, the hashed FDFs were
    # the only independent record of the two SCF meshes.
    for key, file in (("device", scf / "transiesta.fdf"), ("electrode", lead / "electrode.fdf")):
        lines = file.read_text(encoding="utf-8").splitlines()
        start = lines.index("%block kgrid.MonkhorstPack") + 1
        grid = summary["grids"][key]
        if [int(lines[start + i].split()[i]) for i in range(3)] != grid:
            raise ValueError(f"{key} k mesh inconsistent with {file}")
    if (spec["upstream_sha256"] != upstream or inputs["upstream_sha256"] != upstream
            or saved["upstream_sha256"] != upstream or saved["contacts"] != contacts
            or inputs["contacts"] != contacts
            or identity["spin"] != spec["spin"] or spec["spin"] != result["spin"]
            or summary["fermi_eV"] != result["fermi_ev"] or spec["fermi_eV"] != result["fermi_ev"]
            or identity["smearing_eV"] != spec["smearing_eV"]
            or spec["kgrid"] != inputs["kgrid"]
            or spec["contacts"] != contacts or contacts.get("passed") is not True
            or identity["geometry"] != sha(geom / "final_geometry.json")
            or result["geometry_sha256"] != identity["geometry"]
            or result["contacts_sha256"] != sha(geom / "contacts.json")
            or result["open_boundary_converged"] is not True
            or result["files"]["geometry.json"] != identity["geometry"]
            or result["files"]["electrode.HSX"] != electrode["files"]["electrode.HSX"]
            or result["files"]["electrode.TSDE"] != electrode["files"]["electrode.TSDE"]
            or any(result["files"][n] != inputs["files"][n]
                   for n in ("transiesta.fdf", "device.TS.HSX", "electrode.HSX"))):
        raise ValueError(f"{root}: inconsistent upstream transport evidence")
    spin = identity["spin"]
    raw = _raw_files(spin)
    if any(n not in spec["files"] for n in [*raw, "transmission.tsv", "tbtrans-input.json"]):
        raise ValueError("missing spectrum digests")
    e, t, sources = normalize_spectra([tbt / n for n in raw], spin)
    table = np.loadtxt(tbt / "transmission.tsv", ndmin=2)
    expected = np.loadtxt(tbt / "energies.dat", ndmin=2)[:, 0]
    if (saved["points"] != len(e) or table.shape != (len(e), t.shape[1]+1) or sources != spec["sources"]
            or not np.allclose(table, np.column_stack((e, t)), atol=1.e-12, rtol=1.e-10)
            or expected.shape != e.shape or not np.allclose(e, expected, atol=1.e-8, rtol=1.e-6)):
        raise ValueError("spectrum does not reproduce the requested grid and raw NetCDF")
    calc = conductance(e, t, identity["temperature_K"])
    if calc["warnings"] or any(not math.isclose(summary[k], calc[k], rel_tol=1.e-10)
                               for k in ("G_over_G0", "G_S")):
        raise ValueError(f"{root}: conductance inconsistent or thermal sampling insufficient")
    geometry = read_json(geom / "final_geometry.json")
    layers = len(geometry["contacts"]["left"]["layer_ids"])
    # Fractional coordinates can differ at roundoff when the third lattice
    # vector tilts. Retain the exact source records and compare coordinates
    # separately. Weights and the ordering of points must still match.
    points = np.asarray(sources[0]["k_points"], dtype=float)
    if points.ndim != 2 or not len(points) or points.shape[1] != 3:
        raise ValueError("missing k-point coordinates")
    sampling = [{k: v for k, v in channel.items() if k != "k_points"} for channel in sources]
    protocol = (summary["grids"], identity["molecule"], identity["temperature_K"], spin,
                identity["smearing_eV"], _common_fdf(scf), inputs["files"]["energies.dat"],
                inputs["files"]["tbtrans.fdf"], sampling, electrode["files"]["electrode.HSX"],
                electrode["files"]["electrode.TSDE"],
                {k: v for k, v in result["files"].items() if k.endswith((".psml", ".psf"))})
    row = dict(name=root.name, layers=layers, grids=summary["grids"],
               points=len(e), temperature_K=identity["temperature_K"],
               G_over_G0=calc["G_over_G0"], G_S=calc["G_S"], fermi_eV=summary["fermi_eV"],
               T_EF=conductance(e, t, 0.)["G_over_G0"], screening=result["screening"]["status"],
               geometry_sha256=identity["geometry"], results_sha256=summary["results_sha256"],
               spectrum_sha256=sha(tbt / "spectrum.json"),
               distances_A=[contacts["contacts"][s]["neighbors"][0]["distance_A"]
                            for s in ("left", "right")])
    return row, protocol, geometry, read_json(lead / "geometry.json"), contacts.get("fixed_geometry"), points


def compare(reference, variant, tolerance=.01):
    """Use signed (variant - reference) / reference at the collected temperature."""
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be positive and finite")
    try:
        ref, p, source, lead, _, k = _load(reference)
        var, q, target, other_lead, change, kp = _load(variant)
        if p != q or lead != other_lead:
            raise ValueError("incompatible electrodes, transport settings or sampling")
        if k.shape != kp.shape or not np.allclose(k, kp, atol=1.e-12, rtol=0):
            raise ValueError("different k-point coordinates")
        if not change or change["source_geometry_sha256"] != ref["geometry_sha256"]:
            raise ValueError("variant must be derived from the reference geometry")
        rebuilt, mapping = resize_device(source, lead, var["layers"])
        if (rebuilt != target or any(change[key] != v for key, v in mapping.items())
                or change["target_relaxed"] is not False):
            raise ValueError("fixed contact geometry or atom mapping changed")
    except (KeyError, TypeError, IndexError, AttributeError) as exc:
        raise ValueError(f"incomplete thickness evidence: {exc}") from exc
    g = ref["G_over_G0"]
    rel = (var["G_over_G0"]-g)/g if g else None
    agrees = rel is not None and abs(rel) <= tolerance
    screened = all(r["screening"] == "passed" for r in (ref, var))
    return dict(schema="smj.siesta-thickness.v1", reference=ref, variant=var,
                max_kpoint_difference=float(np.max(np.abs(k-kp))), k_points=len(k),
                relative_change=rel, tolerance=tolerance, conductance_agrees=agrees,
                screening_passed=screened, passed=agrees and screened)


def verified(path, reference, variant, *, tolerance=.01):
    """Replay the ordered comparison; never resolve a run by its saved name."""
    saved = read_json(path)
    if (not all(isinstance(saved.get(k), dict) for k in ("reference", "variant"))
            or saved.get("schema") != "smj.siesta-thickness.v1"
            or type(saved.get("tolerance")) not in (float, int)
            or saved["tolerance"] != tolerance):
        raise ValueError("thickness schema or tolerance mismatch")
    fresh = compare(reference, variant, tolerance)
    # Early v1 had no explicit grids. Its spectrum and result digests bind the
    # sampling; compare() also checks the actual NetCDF coordinates and weights.
    if all("grids" not in saved[side] for side in ("reference", "variant")):
        for side in ("reference", "variant"):
            saved[side]["grids"] = fresh[side]["grids"]
    if (saved != fresh or any(saved.get(k) is not fresh[k]
                              for k in ("passed", "conductance_agrees", "screening_passed"))):
        raise ValueError("stale or inconsistent thickness evidence")
    return fresh


def render_markdown(data):
    rows = (data["reference"], data["variant"])
    rel = data["relative_change"]
    change = "参考电导为零，无法计算" if rel is None else f"{100*rel:+.4f}%"
    verdict = "通过" if data["passed"] else "未通过"
    lines = ["# 固定接触几何的 Au(111) 厚度对照", "",
             "| 任务 | 每侧层数 | 温度 (K) | G/G₀ | T(EF) | 屏蔽 |",
             "|---|---:|---:|---:|---:|---|"]
    for r in rows:
        lines.append(f"| {r['name']} | {r['layers']} | {r['temperature_K']:g} | "
                     f"{r['G_over_G0']:.9g} | {r['T_EF']:.9g} | {r['screening']} |")
    lines.extend(["", f"以首行为参考，积分电导相对变化为 {change}。"
                  f"按 {100*data['tolerance']:g}% 容差和两组屏蔽判据，本次对照{verdict}。",
                  "", "结论限于这两个厚度与相同接触构型。新厚度未经离子弛豫。"])
    return "\n".join(lines)
