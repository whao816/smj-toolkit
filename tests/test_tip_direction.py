"""``electrode.tip_direction``：open_face（默认）/ axis（旧行为）/ lone_pair / sandwich。

``open_face`` 逐锚把 tip 放在锚原子烷基取代基（S–CH3 的甲基碳）的反面：取代基在
核心平面同侧时两枚 tip 同侧（syn 构象的物理结果），分侧时自然分居两侧（anti）。
判不出开口面（无烷基取代基 / 取代基躺在核心平面里 / 非平面分子）时逐锚回退 axis。

``lone_pair`` 解决的是间位取代 SMe 分子里 S···S 连线与 S–C(Me) 近共线的问题：
沿 axis 放 tip 会把金属压进甲基，此时应沿 C–S–C 角平分线的反向放置。

本组测试只锁几何方向与配置校验，不跑 prepare/collect。
"""
from __future__ import annotations

import math
from pathlib import Path

import pytest

from smj.config import load_config
from smj.errors import ConfigError, StageError
from smj.stages.aims_tip_relax import AimsTipRelaxStage

# 两个合成的 S(C)(C) 中心，相距 10 Å；每个 S 恰有 2 个 1.5 Å 近邻，夹角 90°。
# 孤对方向 = -(C1-S + C2-S) 的单位向量 = (-0.7071, -0.7071, 0)。
_SYM_XYZ = """6
synthetic C-S-C x2
S   0.000  0.000  0.000
C   1.500  0.000  0.000
C   0.000  1.500  0.000
S  10.000  0.000  0.000
C  11.500  0.000  0.000
C  10.000  1.500  0.000
"""

# 左侧 S 只有 1 个近邻：lone_pair 无法定义角平分线，必须 fail-closed。
_ONE_NEIGHBOR_XYZ = """2
one-neighbor S
S  0.000  0.000  0.000
C  1.500  0.000  0.000
"""


def _config_yaml(root: Path, value: str) -> Path:
    cfg = root / "run.yaml"
    cfg.write_text(
        "run:\n  name: t\n  mode: dry-run\n"
        "molecule:\n  xyz: molecule.xyz\n"
        "electrode:\n  tip_direction: %s\n" % value,
        encoding="utf-8")
    return cfg


def _xyz(root: Path, text: str) -> Path:
    path = root / "molecule.xyz"
    path.write_text(text, encoding="utf-8")
    return path


def _linked_xyz(left_z: float, right_z: float, in_plane_methyls: bool = False) -> str:
    """联苯双 SMe：S2/S16 为锚（1-based 2、16），甲基碳 z=±1.75。

    ``in_plane_methyls=True`` 时两个甲基碳及其 H 都躺在环平面里（开口面不确定）。
    """
    atoms: list[tuple[str, float, float, float]] = [
        ("C", 1.4, 0.0, 0.0), ("S", 3.0, 0.0, 0.0),
    ]
    if in_plane_methyls:
        atoms += [("C", 3.0, 0.4, 0.0),
                  ("H", 3.0, 1.49, 0.0), ("H", 3.94, -0.15, 0.0),
                  ("H", 2.06, -0.15, 0.0)]
    else:
        sign = 1.0 if left_z >= 0 else -1.0
        atoms += [("C", 3.0, 0.4, left_z),
                  ("H", 3.0, 0.4, left_z + 1.08 * sign),
                  ("H", 3.85, 0.9, left_z - 0.45 * sign),
                  ("H", 2.15, 0.9, left_z - 0.45 * sign)]
    atoms += [("C", 0.7, 1.2124, 0.0), ("C", -0.7, 1.2124, 0.0),
              ("C", -1.4, 0.0, 0.0), ("C", -0.7, -1.2124, 0.0),
              ("C", 0.7, -1.2124, 0.0), ("C", -3.0, 0.0, 0.0),
              ("C", -3.7, 1.2124, 0.0), ("C", -5.1, 1.2124, 0.0),
              ("C", -5.8, 0.0, 0.0), ("S", -7.4, 0.0, 0.0)]
    if in_plane_methyls:
        atoms += [("C", -7.4, 0.4, 0.0),
                  ("H", -7.4, 1.49, 0.0), ("H", -6.46, -0.15, 0.0),
                  ("H", -8.34, -0.15, 0.0)]
    else:
        sign = 1.0 if right_z >= 0 else -1.0
        atoms += [("C", -7.4, 0.4, right_z),
                  ("H", -7.4, 0.4, right_z + 1.08 * sign),
                  ("H", -6.55, 0.9, right_z - 0.45 * sign),
                  ("H", -8.25, 0.9, right_z - 0.45 * sign)]
    lines = ["%d" % len(atoms), "linked bis-SMe (synthetic)"]
    lines += ["%-2s %9.4f %9.4f %9.4f" % atom for atom in atoms]
    return "\n".join(lines) + "\n"


def test_tip_direction_defaults_to_open_face(workdir):
    cfg = workdir / "run.yaml"
    cfg.write_text("run:\n  name: t\n  mode: dry-run\n"
                   "molecule:\n  xyz: molecule.xyz\n", encoding="utf-8")
    assert load_config(cfg).electrode.tip_direction == "open_face"


def test_tip_direction_accepts_open_face_and_normalizes_case(workdir):
    assert load_config(_config_yaml(workdir, "OPEN_FACE")).electrode.tip_direction == "open_face"


def test_tip_direction_accepts_lone_pair_and_normalizes_case(workdir):
    assert load_config(_config_yaml(workdir, "LONE_PAIR")).electrode.tip_direction == "lone_pair"


def test_tip_direction_accepts_sandwich_and_normalizes_case(workdir):
    assert load_config(_config_yaml(workdir, "SANDWICH")).electrode.tip_direction == "sandwich"


def test_tip_direction_rejects_unknown_value(workdir):
    with pytest.raises(ConfigError, match="electrode.tip_direction"):
        load_config(_config_yaml(workdir, "sideways"))


def test_axis_returns_none_directions(workdir):
    xyz = _xyz(workdir, _SYM_XYZ)
    assert AimsTipRelaxStage._tip_directions(xyz, 1, 4, "axis") == (None, None)


def _unit(vx: float, vy: float, vz: float) -> tuple[float, float, float]:
    length = math.sqrt(vx * vx + vy * vy + vz * vz)
    return (vx / length, vy / length, vz / length)


def _cos(a, b) -> float:
    return sum(x * y for x, y in zip(a, b))


def test_open_face_puts_tip_opposite_the_methyl(workdir):
    # 左甲基在 +z、右甲基在 -z：两侧方向应各自指向甲基反面，且两方向相反。
    xyz = _xyz(workdir, _linked_xyz(1.75, -1.75))
    left, right = AimsTipRelaxStage._tip_directions(xyz, 2, 16, "open_face")
    assert _cos(left, _unit(0.0, 0.4, 1.75)) < -0.6
    assert _cos(right, _unit(0.0, 0.4, -1.75)) < -0.6
    assert _cos(left, right) < -0.9


def test_open_face_same_side_methyls_give_same_direction(workdir):
    # 两甲基都在 +z：开口面朝 -z，两枚 tip 同侧——这就是 syn 构象的物理结果。
    xyz = _xyz(workdir, _linked_xyz(1.75, 1.75))
    left, right = AimsTipRelaxStage._tip_directions(xyz, 2, 16, "open_face")
    assert _cos(left, _unit(0.0, 0.4, 1.75)) < -0.6
    assert _cos(right, _unit(0.0, 0.4, 1.75)) < -0.6
    assert _cos(left, right) > 0.9


def test_open_face_in_plane_methyls_fall_back_to_axis(workdir):
    xyz = _xyz(workdir, _linked_xyz(0.0, 0.0, in_plane_methyls=True))
    assert AimsTipRelaxStage._tip_directions(xyz, 2, 16, "open_face") == (None, None)


def test_open_face_without_alkyl_falls_back_to_axis(workdir):
    # 苯-1,4-二硫酚：S–H 锚没有烷基取代基 → 两枚 tip 都回退 axis。
    atoms = [("C", 1.4, 0.0, 0.0), ("C", 0.7, 1.2124, 0.0),
             ("C", -0.7, 1.2124, 0.0), ("C", -1.4, 0.0, 0.0),
             ("C", -0.7, -1.2124, 0.0), ("C", 0.7, -1.2124, 0.0),
             ("S", 3.0, 0.0, 0.0), ("H", 3.0, 0.0, 1.33),
             ("S", -3.0, 0.0, 0.0), ("H", -3.0, 0.0, 1.33)]
    text = "\n".join(["%d" % len(atoms), "benzene-1,4-dithiol"]
                     + ["%-2s %9.4f %9.4f %9.4f" % atom for atom in atoms]) + "\n"
    xyz = _xyz(workdir, text)
    assert AimsTipRelaxStage._tip_directions(xyz, 7, 9, "open_face") == (None, None)


def test_sandwich_places_tips_on_opposite_faces(workdir):
    # 平面分子：法向 ±z，left 沿 +n、right 沿 −n，两枚 tip 分居平面两侧。
    xyz = _xyz(workdir, _linked_xyz(0.0, 0.0, in_plane_methyls=True))
    left, right = AimsTipRelaxStage._tip_directions(xyz, 2, 16, "sandwich")
    assert left == pytest.approx((0.0, 0.0, 1.0), abs=1e-6)
    assert right == pytest.approx((0.0, 0.0, -1.0), abs=1e-6)


def test_sandwich_rejects_core_without_a_plane(workdir):
    text = "2\ncollinear\nC 1.4 0.0 0.0\nS -1.4 0.0 0.0\n"
    xyz = _xyz(workdir, text)
    with pytest.raises(StageError, match="sandwich"):
        AimsTipRelaxStage._tip_directions(xyz, 1, 2, "sandwich")


def test_lone_pair_points_opposite_the_two_bonds(workdir):
    xyz = _xyz(workdir, _SYM_XYZ)
    left, right = AimsTipRelaxStage._tip_directions(xyz, 1, 4, "lone_pair")
    for vec in (left, right):
        assert vec == pytest.approx((-0.70710678, -0.70710678, 0.0), abs=1e-6)
        assert sum(component * component for component in vec) == pytest.approx(1.0)


def test_lone_pair_requires_exactly_two_neighbors(workdir):
    xyz = _xyz(workdir, _ONE_NEIGHBOR_XYZ)
    with pytest.raises(StageError, match="恰有 2 个近邻"):
        AimsTipRelaxStage._tip_directions(xyz, 1, 1, "lone_pair")


def test_unknown_mode_fails_closed(workdir):
    xyz = _xyz(workdir, _SYM_XYZ)
    with pytest.raises(StageError, match="tip_direction"):
        AimsTipRelaxStage._tip_directions(xyz, 1, 4, "sideways")
