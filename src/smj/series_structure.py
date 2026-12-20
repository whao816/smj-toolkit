"""Signed coordinates from B1 final devices; difference only adjacent, usable frames."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .contact_geometry import SIDES, read_atoms
from .errors import SmjError
from .series_protocol import signature
from .siesta.io import read_json


def _geometry(source):
    root = Path(source["run_dir"])
    if source["backend"] == "transiesta":
        device = read_json(root / "siesta_junction_relax/final_geometry.json")
        xyz = np.asarray(device["positions"], dtype=float)
        elements = device["elements"]
        metals, layers = {}, []
        for side in SIDES:
            c = device["contacts"][side]
            metals[side] = [i for layer in c["layer_ids"] for i in layer] + c["tip_ids"]
            layers.append([len(layer) for layer in c["layer_ids"]])
        molecule = set(device["mapping"]["original_to_device"].values())
    else:
        meta = read_json(root / "electrode_build/electrode_metadata.json")
        atoms = read_atoms(root / "aims_scf/geometry.in")
        elements = [a.element for a in atoms]
        xyz = np.array([a.coord() for a in atoms])
        metals = {side: meta[side + "_electrode_indices"] for side in SIDES}
        layers = [len(metals[side]) for side in SIDES]
        molecule = set(range(1, len(atoms)+1)) - set(metals["left"]) - set(metals["right"])
    return xyz, metals, molecule, signature([elements, metals, layers])


def _unit(v):
    length = np.linalg.norm(v)
    if length <= 1e-10 or not math.isfinite(length):
        raise ValueError("退化或共线原子无法定义二面角")
    return v / length


def _dihedral(xyz, ids, molecule):
    if not set(ids) <= molecule:
        raise ValueError("torsion_atoms 不是最终器件中的四个分子原子")
    a, b, c, d = xyz[np.array(ids)-1]
    axis = _unit(c-b)
    v, w = (_unit(u - axis*np.dot(u, axis)) for u in (a-b, d-c))
    return math.degrees(math.atan2(np.dot(np.cross(axis, v), w), np.dot(v, w)))


def _distance(xyz, ref, metals):
    normal = np.array(ref["normal"], dtype=float) / math.hypot(*ref["normal"])
    projections = []
    for side in SIDES:
        if not set(ref[side]) <= set(metals[side]):
            raise ValueError(f"{side} 参考面原子不属于本侧金属")
        plane = xyz[np.array(ref[side])-1]
        if np.linalg.matrix_rank(plane - plane[0], tol=1e-9) < 2:
            raise ValueError("参考面原子共线")
        projections.append(float(np.dot(plane.mean(axis=0), normal)))
    distance = projections[1] - projections[0]
    if not math.isfinite(distance) or distance <= 0:
        raise ValueError("参考面法向应从左电极指向右电极")
    return distance


def _measure(row, source, p):
    torsion = "torsion_atoms" in p
    point = {k: row[k] for k in ("member_id", "source_id", "frame", "group_id", "destination",
                                 "value", "G_over_G0", "S_uV_per_K", "geometry_sha256")}
    point.update(coordinate=None, coordinate_unit="degree" if torsion else "angstrom",
                 plane_distance_A=None, layout_sha256=None, segment_id=None, previous_member_id=None,
                 dG_over_G0_dx=None, dS_dx=None, status="unavailable", reason_codes=[], detail=None)
    if row["destination"] != "eligible":
        point["reason_codes"].append(row["destination"])
    if row["destination"] == "invalid" or not source["contact"].get("sides"):
        return point
    try:
        xyz, metals, molecule, point["layout_sha256"] = _geometry(source)
        if torsion:
            point["coordinate"] = _dihedral(xyz, p["torsion_atoms"], molecule)
        else:
            point["plane_distance_A"] = _distance(xyz, p["reference_planes"], metals)
    except (OSError, SmjError, ValueError, KeyError, TypeError, IndexError, ArithmeticError, np.linalg.LinAlgError) as exc:
        point["reason_codes"].append("invalid_coordinate")
        point["detail"] = str(exc)
    return point


def _origin(points, frame):
    ref = next(x for x in points if x["frame"] == frame)
    for x in points:
        if x["plane_distance_A"] is None:
            continue
        if ref["destination"] != "eligible" or ref["plane_distance_A"] is None:
            x["reason_codes"].append("missing_reference_frame")
        elif x["layout_sha256"] != ref["layout_sha256"] or x["group_id"] != ref["group_id"]:
            x["reason_codes"].append("incompatible_reference_planes")
        else:
            x["coordinate"] = x["plane_distance_A"] - ref["plane_distance_A"]


def _break(previous, current, step, direction):
    if current["frame"] != previous["frame"] + 1:
        return "frame_gap"
    if current["group_id"] != previous["group_id"] or current["layout_sha256"] != previous["layout_sha256"]:
        return "protocol_change"
    if abs(step) <= 1e-10:
        return "repeated_coordinate"
    if current["coordinate_unit"] == "degree" and abs(step) >= 180:
        return "angular_wrap"
    if direction * step < 0:
        return "direction_reversal"
    return None


def structure(data):
    p = data["parameters"]
    lookup = {s["source_id"]: s for s in data["sources"]}
    points = [_measure(row, lookup[row["source_id"]], p)
              for row in sorted(data["rows"], key=lambda r: r["frame"])]
    if "reference_planes" in p:
        _origin(points, p["reference_planes"]["reference_frame"])
    unit = points[0]["coordinate_unit"]
    data["units"].update(coordinate=unit, plane_distance_A="angstrom",
                         dG_over_G0_dx=f"1/{unit}", dS_dx=f"uV/K/{unit}")
    p.update(coordinate_index_base=1, slope_method="adjacent secant within segment", step_floor=1e-10)
    previous, direction, segment = None, 0, 0
    for x in points:
        if x["destination"] != "eligible" or x["coordinate"] is None:
            previous = None
            continue
        x["status"] = "ok"
        if previous is not None:
            step = x["coordinate"] - previous["coordinate"]
            reason = _break(previous, x, step, direction)
            if reason:
                x["reason_codes"].append(reason)
                previous = None
        if previous is None:
            segment += 1
            direction = 0
        else:
            direction = 1 if step > 0 else -1
            x["previous_member_id"] = previous["member_id"]
            for field, slope in (("G_over_G0", "dG_over_G0_dx"), ("S_uV_per_K", "dS_dx")):
                if x[field] is not None and previous[field] is not None:
                    value = (x[field] - previous[field]) / step
                    if math.isfinite(value):
                        x[slope] = value
                    else:
                        x["reason_codes"].append("slope_out_of_range")
        x["segment_id"] = segment
        previous = x
    return points
