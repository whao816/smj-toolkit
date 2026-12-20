"""Shared geometry checks for explicit cluster poses and archived AIMS contacts."""
from __future__ import annotations

import math

from .junction.contacts import load_molecule
from .junction.surface_index import electrode_members
from .junction.validate import _anchor_chemistry

SIDES = ("left", "right")


def read_atoms(path):
    """Do not allow a skipped atom line to change the meaning of a 1-based ID."""
    atoms = load_molecule(path)
    lines = path.read_text(encoding="utf-8").splitlines()
    if path.suffix.lower() == ".xyz":
        header = bool(lines and lines[0].strip().isdigit())
        count = int(lines[0]) if header else len(atoms)
        records = [line for line in lines[2 if header else 0:] if line.strip()]
    else:
        records = [line for line in lines if line.strip() and line.split()[0] in ("atom", "atom_frac")]
        count = len(records)
    if len(atoms) != count or len(records) != count or not all(
            math.isfinite(v) for atom in atoms for v in atom.coord()):
        raise ValueError(f"{path}：原子行缺失、格式错误或坐标非有限")
    return atoms


def atom_id(value, n, field):
    if type(value) is not int or not 1 <= value <= n:
        raise ValueError(f"{field} 必须是 1..{n} 的整数原子编号")
    return value


def chemistry(atoms, anchor_id):
    """Use the existing geometric sulfur classifier, not a molecular name."""
    if atoms[anchor_id - 1].element != "S":
        return None
    return _anchor_chemistry([a.coord() for a in atoms], [a.element for a in atoms], anchor_id - 1)


def cluster_sides(atoms, meta, metal):
    """Validate role and ownership before using either tip or a surface atom."""
    n = len(atoms)
    if meta.get("final_atom_count", n) != n:
        raise ValueError("electrode_metadata.json 与几何原子数不符")
    anchors = [atom_id(meta.get(f"{s}_linker_index"), n, f"{s}_linker_index") for s in SIDES]
    tips = [atom_id(meta.get(f"{s}_tip_index"), n, f"{s}_tip_index") for s in SIDES]
    if len(set(anchors + tips)) != 4 or any(atoms[i - 1].element == metal for i in anchors):
        raise ValueError("左右锚点与 tip 编号重复或锚点被标成电极金属")
    result = {}
    for side, anchor, tip, opposite in zip(SIDES, anchors, tips, reversed(anchors)):
        point = atoms[tip - 1].coord()
        if (atoms[tip - 1].element != metal or
                math.dist(point, atoms[anchor - 1].coord()) >= math.dist(point, atoms[opposite - 1].coord())):
            raise ValueError(f"{side} tip 元素或左右归属错误")
        ids = meta.get(f"{side}_electrode_indices")
        method = "metadata"
        if ids is None:
            ids = [i + 1 for i in electrode_members(atoms, meta, side)]
            method = "anchor_axis"
        if not isinstance(ids, list):
            raise ValueError(f"{side}_electrode_indices 必须是编号列表")
        members = {atom_id(i, n, side) for i in ids}
        surface = meta.get(f"{side}_surface_indices", [])
        if (len(members) != len(ids) or tip not in members or not set(surface) <= members
                or any(atoms[i - 1].element != metal for i in members)):
            raise ValueError(f"{side} 电极成员与 tip、表面或金属元素不符")
        result[side] = dict(anchor_id=anchor, tip_id=tip, members=sorted(members), assignment=method)
    left, right = (set(result[s]["members"]) for s in SIDES)
    if left & right or (left | right) != {i for i, a in enumerate(atoms, 1) if a.element == metal}:
        raise ValueError("左右电极成员重叠或未完整覆盖金属原子")
    for side, tip, own, other in (("left", tips[0], left, right), ("right", tips[1], right, left)):
        point = atoms[tip - 1].coord()
        own_backing, opposite_backing = own.difference(tips), other.difference(tips)
        if own_backing and opposite_backing and (
                min(math.dist(point, atoms[i - 1].coord()) for i in own_backing) >=
                min(math.dist(point, atoms[i - 1].coord()) for i in opposite_backing)):
            raise ValueError(f"{side} tip 与本侧电极的空间归属不符")
    return result
