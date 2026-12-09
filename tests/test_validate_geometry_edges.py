"""建结几何硬闸门的边界回归（validate_junction_geometry）。

2026-12-09 变异测试：``src/smj/junction/validate.py`` 18 个变异体只被杀 1 个。
本文件把几何闸门的每条分支——表面索引合法/越界/相交/非金属、输运轴左右侧、
接触重叠、锚定化学（硫醇盐/硫醚/完整硫醇/非 S/非 Au/未识别）——钉成回归。

口径来源：``smj review`` 的结构复核直接调用该函数，over-eager 的 error 会挡掉
合法结构，漏判则会把左右电极相交的结放给 AITRANSS（"share the same atoms"）。
"""
from __future__ import annotations

import pytest

from smj.junction.geometry import Atom, write_aims_geometry
from smj.junction.validate import validate_junction_geometry


def _atoms(rows):
    return [Atom(el, float(x), float(y), float(z)) for el, x, y, z in rows]


def _base_atoms() -> list[Atom]:
    """z 轴输运：S–C–C–S 分子链，两侧各 3 个 Au；Au–S = 2.42 Å。"""
    return _atoms([
        ("S", 0.0, 0.0, -2.00),      # 1 左锚定
        ("C", 0.0, 0.0, -0.18),      # 2
        ("C", 0.0, 0.0, 1.36),       # 3
        ("S", 0.0, 0.0, 3.18),       # 4 右锚定
        ("Au", 0.0, 0.0, -9.42),     # 5 左电极外层
        ("Au", 0.0, 0.0, -6.92),     # 6
        ("Au", 0.0, 0.0, -4.42),     # 7 左 tip / 左表面
        ("Au", 0.0, 0.0, 5.60),      # 8 右 tip / 右表面
        ("Au", 0.0, 0.0, 8.10),      # 9
        ("Au", 0.0, 0.0, 10.60),     # 10
    ])


def _base_metadata() -> dict:
    return {
        "left_surface_indices": [7],
        "right_surface_indices": [8],
        "left_electrode_indices": [5, 6, 7],
        "right_electrode_indices": [8, 9, 10],
        "left_linker_index": 1,
        "right_linker_index": 4,
        "left_tip_index": 7,
        "right_tip_index": 8,
    }


def _run(workdir, *, atoms=None, metadata=None) -> dict:
    atoms = atoms if atoms is not None else _base_atoms()
    metadata = metadata if metadata is not None else _base_metadata()
    geo = workdir / "geometry.in"
    write_aims_geometry(geo, atoms)
    return validate_junction_geometry(workdir, metadata=metadata, geometry=geo)


def _check(report: dict, name: str) -> dict:
    hits = [c for c in report["checks"] if c["name"] == name]
    assert len(hits) == 1, [c["name"] for c in report["checks"]]
    return hits[0]


def test_clean_geometry_passes_all_checks(workdir):
    report = _run(workdir)
    assert report["passed"] is True, report["checks"]
    assert report["errors"] == 0
    for name in ("junction_geom_surface_valid", "junction_geom_surface_side",
                 "junction_geom_contacts", "junction_geom_anchor_aus",
                 "junction_geom_electrode_extent", "electrodes_disjoint"):
        assert _check(report, name)["passed"] is True, name
    assert _check(report, "au_s_bond")["passed"] is True


def test_missing_geometry_is_an_input_error(workdir):
    report = validate_junction_geometry(workdir, metadata=_base_metadata())
    assert report["passed"] is False and report["errors"] == 1
    check = _check(report, "junction_geom_inputs")
    assert check["passed"] is False
    assert "geometry.in 缺失" in check["detail"]


def test_missing_metadata_reports_metadata_error(workdir):
    geo = workdir / "geometry.in"
    write_aims_geometry(geo, _base_atoms())
    report = validate_junction_geometry(workdir, metadata=None, geometry=geo)
    assert report["passed"] is False
    check = _check(report, "junction_geom_metadata")
    assert "electrode_metadata.json 缺失" in check["detail"]


def test_empty_surface_indices_are_rejected_with_aitranss_hint(workdir):
    md = _base_metadata()
    md["left_surface_indices"] = []
    check = _check(_run(workdir, metadata=md), "junction_geom_surface_valid")
    assert check["passed"] is False
    assert "表面索引为空" in check["detail"]
    # 这条 error 的文案必须点出下游症状，读者才知道为什么卡在这里。
    assert "share the same atoms" in check["detail"]


def test_out_of_range_surface_index_does_not_crash(workdir):
    """越界索引过去直接 IndexError；现在是 error check（回归 2026-12-09）。"""
    md = _base_metadata()
    md["left_surface_indices"] = [7, 99]
    report = _run(workdir, metadata=md)
    assert report["passed"] is False
    check = _check(report, "junction_geom_surface_valid")
    assert "索引越界" in check["detail"] and "99" in check["detail"]
    # 越界后侧别检查也不能抛 IndexError。
    assert _check(report, "junction_geom_surface_side")["passed"] is True


def test_intersecting_left_right_surfaces_are_rejected(workdir):
    md = _base_metadata()
    md["right_surface_indices"] = [7]
    check = _check(_run(workdir, metadata=md), "junction_geom_surface_valid")
    assert check["passed"] is False
    assert "左右表面索引相交" in check["detail"]


def test_surface_atom_of_wrong_element_is_rejected(workdir):
    atoms = _base_atoms()
    atoms[6] = Atom("Ag", 0.0, 0.0, -4.42)
    check = _check(_run(workdir, atoms=atoms), "junction_geom_surface_valid")
    assert check["passed"] is False
    assert "表面原子非 Au" in check["detail"]


def test_surface_index_on_the_wrong_side_is_rejected(workdir):
    md = _base_metadata()
    # 把一个"右侧"的表面索引指到左电极 tip 上。
    md["right_surface_indices"] = [7]
    md["left_surface_indices"] = [8]
    check = _check(_run(workdir, metadata=md), "junction_geom_surface_side")
    assert check["passed"] is False
    assert check["value"]["axis"] == "z"
    # 左索引在右、右索引在左：两处都算错（顺序按 L 再 R）。
    assert sorted(check["value"]["wrong"]) == [7, 8]


def test_overlapping_atoms_are_rejected(workdir):
    atoms = _base_atoms()
    atoms[1] = Atom("C", 0.0, 0.0, -2.10)   # 与 S1 只差 0.10 Å
    check = _check(_run(workdir, atoms=atoms), "junction_geom_contacts")
    assert check["passed"] is False
    assert "短于元素对键长下限" in check["detail"]


def test_electrodes_must_be_disjoint(workdir):
    md = _base_metadata()
    md["right_electrode_indices"] = [7, 9, 10]
    check = _check(_run(workdir, metadata=md), "electrodes_disjoint")
    assert check["passed"] is False
    assert check["value"] == [7]
    assert "左右电极索引相交" in check["detail"]


def test_electrodes_disjoint_not_applicable_without_electrode_indices(workdir):
    md = _base_metadata()
    md.pop("left_electrode_indices")
    check = _check(_run(workdir, metadata=md), "electrodes_disjoint")
    assert check["applicable"] is False
    assert "缺 left/right_electrode_indices" in check["detail"]


def test_thiolate_s_gold_inside_band_passes(workdir):
    check = _check(_run(workdir), "au_s_bond")
    assert check["passed"] is True
    assert check["value"] == pytest.approx(2.42)
    assert "2.40–2.44 A" in check["detail"]


def test_thiolate_s_gold_outside_band_warns(workdir):
    atoms = _base_atoms()
    # 两侧 tip 都拉到 2.60 Å（左 S1=-2.00、右 S4=3.18），保持电极层间距 2.5 Å。
    atoms[4] = Atom("Au", 0.0, 0.0, -9.60)
    atoms[5] = Atom("Au", 0.0, 0.0, -7.10)
    atoms[6] = Atom("Au", 0.0, 0.0, -4.60)
    atoms[7] = Atom("Au", 0.0, 0.0, 5.78)
    atoms[8] = Atom("Au", 0.0, 0.0, 8.28)
    atoms[9] = Atom("Au", 0.0, 0.0, 10.78)
    check = _check(_run(workdir, atoms=atoms), "au_s_bond")
    assert check["passed"] is False
    assert check["severity"] == "warn"
    assert "偏离 2.40–2.44 A 有源带" in check["detail"]


def test_thioether_sulfur_is_not_held_to_thiolate_band(workdir):
    atoms = _base_atoms()
    # 两个锚定 S 都接第二个 C，保证不论 min-distance 选中哪一端都是硫醚。
    atoms.append(Atom("C", 1.80, 0.0, -2.00))
    atoms.append(Atom("C", 1.80, 0.0, 3.18))
    report = _run(workdir, atoms=atoms)
    anchor = _check(report, "junction_geom_anchor_aus")
    assert anchor["passed"] is True
    assert anchor["value"]["chemistry"] == "thioether"
    assert "硫醚" in anchor["detail"] and "不适用" in anchor["detail"]
    assert _check(report, "au_s_bond")["applicable"] is False


def test_full_thiol_is_not_held_to_thiolate_band(workdir):
    atoms = _base_atoms()
    # 两个锚定 S 都带 S–H = 1.34 Å -> 完整硫醇（不依赖 min-distance 选中哪端）。
    atoms.append(Atom("H", 0.0, 0.0, -3.34))
    atoms.append(Atom("H", 0.0, 0.0, 4.52))
    report = _run(workdir, atoms=atoms)
    anchor = _check(report, "junction_geom_anchor_aus")
    assert anchor["value"]["chemistry"] == "thiol"
    assert "完整硫醇" in anchor["detail"]
    assert _check(report, "au_s_bond")["applicable"] is False


def test_non_sulfur_anchor_reports_distance_without_band(workdir):
    atoms = _base_atoms()
    atoms[0] = Atom("N", 0.0, 0.0, -2.00)       # 左锚定换成 N（胺/吡啶）
    # 左 tip 收到 2.30 Å，保证 min-distance 选中的是 N 端。
    atoms[6] = Atom("Au", 0.0, 0.0, -4.30)
    report = _run(workdir, atoms=atoms)
    anchor = _check(report, "junction_geom_anchor_aus")
    assert anchor["passed"] is True
    assert "非 S" in anchor["detail"] and "不作偏离判定" in anchor["detail"]
    assert _check(report, "au_s_bond")["applicable"] is False


def test_non_gold_electrode_reports_without_band(workdir):
    atoms = _atoms([
        ("S", 0.0, 0.0, -2.00), ("C", 0.0, 0.0, -0.18),
        ("C", 0.0, 0.0, 1.36), ("S", 0.0, 0.0, 3.18),
        ("Pt", 0.0, 0.0, -9.42), ("Pt", 0.0, 0.0, -6.92),
        ("Pt", 0.0, 0.0, -4.42), ("Pt", 0.0, 0.0, 5.60),
        ("Pt", 0.0, 0.0, 8.10), ("Pt", 0.0, 0.0, 10.60),
    ])
    md = _base_metadata()
    md["electrode_element"] = "Pt"
    report = _run(workdir, atoms=atoms, metadata=md)
    anchor = _check(report, "junction_geom_anchor_aus")
    assert "仅按 Au 标定" in anchor["detail"]
    assert _check(report, "au_s_bond")["applicable"] is False


def test_unrecognised_anchor_chemistry_is_not_forced_into_band(workdir):
    atoms = _atoms([
        ("S", 0.0, 0.0, -2.00),                  # 孤立 S：无 C/H 邻居
        ("Au", 0.0, 0.0, -9.42), ("Au", 0.0, 0.0, -6.92),
        ("Au", 0.0, 0.0, -4.42), ("Au", 0.0, 0.0, 5.60),
        ("Au", 0.0, 0.0, 8.10), ("Au", 0.0, 0.0, 10.60),
    ])
    md = _base_metadata()
    md["right_linker_index"] = 1
    report = _run(workdir, atoms=atoms, metadata=md)
    anchor = _check(report, "junction_geom_anchor_aus")
    assert anchor["value"]["chemistry"] == "unknown"
    assert "未识别" in anchor["detail"]
    assert _check(report, "au_s_bond")["applicable"] is False


def test_missing_anchor_and_metal_warns_instead_of_guessing(workdir):
    atoms = _atoms([("C", 0.0, 0.0, 0.0), ("C", 0.0, 0.0, 1.54)])
    md = _base_metadata()
    md.pop("left_linker_index")
    md.pop("right_linker_index")
    report = _run(workdir, atoms=atoms, metadata=md)
    anchor = _check(report, "junction_geom_anchor_aus")
    assert anchor["passed"] is False and anchor["severity"] == "warn"
    assert "无法识别锚定原子" in anchor["detail"]
    assert _check(report, "au_s_bond")["applicable"] is False
