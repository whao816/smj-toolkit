"""Change only the bulk-facing ends of a collected Au(111) junction."""
from __future__ import annotations

from copy import deepcopy
from math import prod

import numpy as np

from ..junction.geometry import Atom
from .geometry import _planes, inspect_device


def audit_device(device, lead):
    atoms = [Atom(e, *r) for e, r in zip(device["elements"], device["positions"], strict=True)]
    report = inspect_device(device, lead, atoms, device["cell"])
    if not report["passed"]:
        raise ValueError(", ".join(report["issues"]))
    return report


def _register(block, lead, cell):
    """Reorder within each plane, translating only by transverse cell images."""
    bulk = np.asarray(lead["positions"])
    width = prod(lead["in_plane"])
    inv = np.linalg.inv(cell[:2, :2])
    target = bulk - bulk[0] + block[0]
    order, images = [], []
    for i in range(0, len(bulk), width):
        delta = target[i:i+width, None] - block[None, i:i+width]
        shifts = np.rint(delta[:, :, :2] @ inv).astype(int)
        cost = np.linalg.norm(delta - shifts @ cell[:2], axis=2)
        cols = cost.argmin(axis=1)
        if len(set(cols)) != width or not np.all(cost.min(axis=1) <= 1.e-4):
            raise ValueError("retained planes do not match the bulk electrode")
        order.extend(cols + i)
        images.extend(shifts[np.arange(width), cols])
    return np.array(order), np.array(images)


def resize_device(source, lead, target):
    """Return a fixed geometry and a one-based map to the source (0 for new Au)."""
    left, right = (source["contacts"][s]["layer_ids"] for s in ("left", "right"))
    old = len(left)
    if type(target) is not int or target <= lead["principal_layers"] or target == old:
        raise ValueError("slab_layers must change and leave the surface outside the electrode")
    width = prod(lead["in_plane"])
    n = len(source["elements"])
    movable = set(source["movable_ids"])
    for planes, first in ((left, 1), (right, n-old*width+1)):
        if len(planes) != old:
            raise ValueError("unequal source slab thickness")
        for i, plane in enumerate(planes):
            start = first + i*width
            if (plane != list(range(start, start+width))
                    or any(source["elements"][j-1] != "Au" for j in plane)):
                raise ValueError("invalid Au plane map")
    before = audit_device(source, lead)
    size = len(lead["positions"])
    change = target-old
    offset = change*width
    dz = lead["spacing_A"]
    pos = np.array(source["positions"], dtype=float)
    cell = np.array(source["cell"], dtype=float)
    ids = np.arange(1, n+1)
    if change < 0:
        # Never remove or turn part of the relaxed contact into an ideal lead.
        end = size-offset
        if movable.intersection(ids[:end]) or movable.intersection(ids[-end:]):
            raise ValueError("requested thickness cuts into relaxed layers")
        xyz = pos[-offset:offset].copy()
        ids = ids[-offset:offset].copy()
    else:
        # Continue the ABC stack outward from the two undisturbed terminal planes.
        lo = _planes(lead, -change, change, -change*dz) + pos[0]
        hi = _planes(lead, 1, change, dz) + pos[-width]
        xyz = np.vstack((lo, pos, hi))
        ids = np.pad(ids, offset)
    total = len(xyz)
    device = deepcopy(source)
    images = np.zeros((total, 2), dtype=int)
    for side, start, first in (("left", 0, 0), ("right", total-size, total-target*width)):
        ix = slice(start, start+size)
        order, shifts = _register(xyz[ix], lead, cell)
        xyz[ix] = xyz[ix][order] + shifts @ cell[:2]
        ids[ix] = ids[ix][order]
        images[ix] = shifts
        device["electrode_ids"][side] = list(range(start+1, start+size+1))
        meta = device["contacts"][side]
        meta["layer_ids"] = np.arange(first+1, first+target*width+1).reshape(target, width).tolist()
        meta["surface_ids"] = meta["layer_ids"][-1 if side == "left" else 0]
        meta["anchor_id"] += offset
        meta["tip_ids"] = [j+offset for j in meta["tip_ids"]]

    # Match the bulk C -> A bond across the periodic seam. Only the third
    # lattice vector changes. Do not shear Cartesian positions or refit anchors.
    bulk = np.array(lead["positions"])
    step = bulk[0] + lead["cell"][2] - bulk[-width]
    cell[2, :2] = (xyz[-width:] - xyz[:width] + step).mean(axis=0)[:2]
    cell[2, 2] += 2*change*dz
    shift = np.array([0., 0., (change+.5)*dz])
    xyz += shift
    retained = ids > 0
    restored = xyz[retained] - shift - images[retained] @ cell[:2]
    error = np.linalg.norm(restored - pos[ids[retained]-1], axis=1).max()
    if not error < 1.e-8:
        raise ValueError("source coordinates changed during slab resize")
    device["mapping"]["original_to_device"] = {
        k: v+offset for k, v in source["mapping"]["original_to_device"].items()}
    device.update(cell=cell.tolist(), positions=xyz.tolist(), movable_ids=[],
                  fixed_ids=list(range(1, total+1)), constraints="Fixed geometry, no ionic relaxation",
                  orientation="Inherited from the relaxed source junction",
                  elements=[source["elements"][i-1] if i else "Au" for i in ids])
    after = audit_device(device, lead)
    for side in ("left", "right"):
        a, b = before["contacts"][side], after["contacts"][side]
        def neighbors(contact, mapping):
            return sorted((int(mapping[p["id"]-1]), round(p["distance_A"], 8))
                          for p in contact["neighbors"])
        if (a["final_site"] != b["final_site"] or
                neighbors(a, np.arange(1, n+1)) != neighbors(b, ids)):
            raise ValueError(f"{side} contact changed during slab resize")
    return device, {"source_layers": old, "target_layers": target,
                    "source_atom_ids": ids.tolist(), "in_plane_images": images.tolist(),
                    "translation_A": shift.tolist(), "max_coordinate_error_A": float(error)}
