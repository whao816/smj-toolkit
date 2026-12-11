"""review 电极侧检查：电极团簇质心相对分子质心是否分居两侧。

2026-12-11（用户 m02048）：旧流程只按 tip 方向装电极，同侧（共面）器件会
静默通过 review；这里直接测 ``_electrode_sides_report`` 的三档判定。
"""

from __future__ import annotations

from smj.review import ReviewResult, _electrode_sides_report


class _Atom:
    """review 只用到 ``coord()`` 与 ``element``。"""

    def __init__(self, x: float, y: float, z: float, element: str = "C") -> None:
        self._coord = (x, y, z)
        self.element = element

    def coord(self):
        return self._coord


def _meta(original: int = 5, left=3, right=4, left_idx=None, right_idx=None):
    """1-based 索引的 metadata；默认 5 个原始原子（3 分子 + 2 tip）。"""
    return {
        "original_atom_count": original,
        "left_tip_index": left,
        "right_tip_index": right,
        "left_electrode_indices": list(left_idx if left_idx is not None else (4, 6, 7)),
        "right_electrode_indices": list(right_idx if right_idx is not None else (5, 8, 9)),
    }


def _atoms(left_body_z, right_body_z, left_body_x=0.0, right_body_x=0.0):
    atoms = [_Atom(0.0, 0.0, 0.0), _Atom(1.0, 0.0, 0.0), _Atom(0.0, 1.0, 0.0)]
    atoms += [_Atom(0.0, 0.0, 1.0, "Au"), _Atom(0.0, 0.0, 1.0, "Au")]  # 两个 tip
    atoms += [_Atom(0.0, 0.0, left_body_z), _Atom(0.0, 0.0, left_body_z + 1.0)]
    atoms += [_Atom(right_body_x, 0.0, right_body_z), _Atom(right_body_x, 0.0, right_body_z + 1.0)]
    return atoms


def _codes(result):
    return [issue["code"] for issue in result.issues]


def test_same_side_warns():
    result = ReviewResult()
    _electrode_sides_report(result, _atoms(3.0, 4.0), _meta())
    assert _codes(result) == ["electrode_same_side"]
    assert result.issues[0]["severity"] == "warning"
    assert "同一侧" in result.issues[0]["message"]


def test_two_sides_is_info():
    result = ReviewResult()
    _electrode_sides_report(result, _atoms(-4.0, 4.0), _meta())
    assert _codes(result) == ["electrode_two_sides"]
    assert result.issues[0]["severity"] == "info"


def test_perpendicular_is_unclear():
    atoms = [
        _Atom(0.0, 0.0, 0.0),              # 0 分子
        _Atom(0.0, 0.0, 1.0, "Au"),        # 1 左 tip
        _Atom(0.0, 0.0, 1.0, "Au"),        # 2 右 tip
        _Atom(0.0, 0.0, 4.0), _Atom(0.0, 0.0, 5.0),   # 3,4 左电极体（+z）
        _Atom(4.0, 0.0, 0.0), _Atom(5.0, 0.0, 0.0),   # 5,6 右电极体（+x）
    ]
    meta = {"original_atom_count": 3, "left_tip_index": 2, "right_tip_index": 3,
            "left_electrode_indices": [2, 4, 5],
            "right_electrode_indices": [3, 6, 7]}
    result = ReviewResult()
    _electrode_sides_report(result, atoms, meta)
    assert _codes(result) == ["electrode_sides_unclear"]


def test_missing_metadata_is_silent():
    result = ReviewResult()
    _electrode_sides_report(result, _atoms(3.0, 4.0), {"original_atom_count": 5})
    assert _codes(result) == []


def test_old_run_without_electrode_indices_is_silent():
    meta = _meta()
    del meta["left_electrode_indices"]
    result = ReviewResult()
    _electrode_sides_report(result, _atoms(3.0, 4.0), meta)
    assert _codes(result) == []


def test_require_two_sides_blocks_same_side():
    result = ReviewResult()
    _electrode_sides_report(result, _atoms(3.0, 4.0), _meta(), require_two_sides=True)
    assert _codes(result) == ["electrode_same_side"]
    assert result.issues[0]["severity"] == "error"
    assert "require_two_sides" in result.issues[0]["message"]
    assert result.finalize().status == "blocked"


def test_require_two_sides_passes_when_two_sided():
    result = ReviewResult()
    _electrode_sides_report(result, _atoms(-4.0, 4.0), _meta(), require_two_sides=True)
    assert _codes(result) == ["electrode_two_sides"]
    assert result.issues[0]["severity"] == "info"
    assert result.finalize().status == "passed"


def test_require_two_sides_blocks_unclear():
    atoms = [
        _Atom(0.0, 0.0, 0.0),
        _Atom(0.0, 0.0, 1.0, "Au"),
        _Atom(0.0, 0.0, 1.0, "Au"),
        _Atom(0.0, 0.0, 4.0), _Atom(0.0, 0.0, 5.0),
        _Atom(4.0, 0.0, 0.0), _Atom(5.0, 0.0, 0.0),
    ]
    meta = {"original_atom_count": 3, "left_tip_index": 2, "right_tip_index": 3,
            "left_electrode_indices": [2, 4, 5],
            "right_electrode_indices": [3, 6, 7]}
    result = ReviewResult()
    _electrode_sides_report(result, atoms, meta, require_two_sides=True)
    assert _codes(result) == ["electrode_sides_unclear"]
    assert result.issues[0]["severity"] == "error"
    assert result.finalize().status == "blocked"


def test_require_two_sides_blocks_missing_indices():
    result = ReviewResult()
    _electrode_sides_report(result, _atoms(3.0, 4.0), {"original_atom_count": 5},
                            require_two_sides=True)
    assert _codes(result) == ["electrode_sides_unclear"]
    assert result.issues[0]["severity"] == "error"
    assert result.finalize().status == "blocked"
