"""tip_relax 采集时的接触侧检查：同侧/异侧、弛豫中甲基侧号翻转。

这些是 ``aims_tip_relax.collect`` 写进 results 的**事实**（同侧 = 两个半无限电极
落在分子同一侧），不阻断采集；syn 构象两 SMe 同侧时，同侧就是该构象的物理结果。
"""
from __future__ import annotations

import pytest

from smj.junction.geometry import Atom
from smj.stages.aims_tip_relax import _conformer_changed, _contact_sides


def _molecule(left_side: float, right_side: float) -> list[Atom]:
    """苯环双 S–CH3 锚（1-based 1、8），甲基按 side=±1 放在 z=±1.75。"""
    atoms = [
        Atom("S", 2.6, 0.0, 0.0),
        Atom("C", 1.4, 0.0, 0.0),
        Atom("C", 0.7, 1.2124, 0.0),
        Atom("C", -0.7, 1.2124, 0.0),
        Atom("C", -1.4, 0.0, 0.0),
        Atom("C", -0.7, -1.2124, 0.0),
        Atom("C", 0.7, -1.2124, 0.0),
        Atom("S", -2.6, 0.0, 0.0),
    ]
    for sx, side in ((2.6, left_side), (-2.6, right_side)):
        sign = 1.0 if side >= 0 else -1.0
        atoms += [
            Atom("C", sx, 0.4, side),
            Atom("H", sx, 0.4, side + 1.08 * sign),
            Atom("H", sx + 0.85, 0.9, side - 0.45 * sign),
            Atom("H", sx - 0.85, 0.9, side - 0.45 * sign),
        ]
    return atoms


def _with_tips(atoms: list[Atom], left_z: float, right_z: float) -> list[Atom]:
    return atoms + [Atom("Au", 2.6, 0.0, left_z), Atom("Au", -2.6, 0.0, right_z)]


def test_contact_sides_same_face_when_both_tips_above():
    atoms = _with_tips(_molecule(1.75, 1.75), 2.4, 2.4)
    sides = _contact_sides(atoms, 1, 8)
    assert sides is not None
    assert sides["same_face"] is True
    assert sides["cos"] == pytest.approx(1.0, abs=1e-6)
    assert sides["angle_deg"] == pytest.approx(0.0, abs=1e-3)


def test_contact_sides_opposite_when_tips_on_both_faces():
    atoms = _with_tips(_molecule(1.75, -1.75), 2.4, -2.4)
    sides = _contact_sides(atoms, 1, 8)
    assert sides is not None
    assert sides["same_face"] is False
    assert sides["cos"] == pytest.approx(-1.0, abs=1e-6)


def test_contact_sides_unclear_for_perpendicular_bonds():
    atoms = _molecule(1.75, -1.75) + [Atom("Au", 2.6, 0.0, 2.4), Atom("Au", 0.2, 0.0, 0.0)]
    sides = _contact_sides(atoms, 1, 8)
    assert sides is not None
    assert sides["same_face"] is None
    assert sides["angle_deg"] == pytest.approx(90.0, abs=1e-3)


def test_contact_sides_requires_exactly_two_tips():
    atoms = _molecule(1.75, -1.75) + [Atom("Au", 2.6, 0.0, 2.4)]
    assert _contact_sides(atoms, 1, 8) is None


def test_conformer_changed_detects_relation_flip():
    before = _with_tips(_molecule(1.75, -1.75), 2.4, -2.4)
    after = _with_tips(_molecule(-1.75, -1.75), -2.4, 2.4)
    assert _conformer_changed(before, after, 1, 8) is True


def test_conformer_changed_false_when_relation_kept():
    before = _with_tips(_molecule(1.75, -1.75), 2.4, -2.4)
    after = _with_tips(_molecule(1.75, -1.75), 2.2, -2.5)
    assert _conformer_changed(before, after, 1, 8) is False

