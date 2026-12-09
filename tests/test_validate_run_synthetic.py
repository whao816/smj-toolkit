"""合成 run 目录专攻 ``validate_junction_run`` 的产物/协议分支。

2026-12-09 变异测试：``junction/validate.py`` 只杀掉 4/18，存活体集中在
``validate_junction_run`` 里"没有产物 / 有产物但缺件 / 开壳层协议"这些分支——
它们要一个合成 run 目录才能走到。本文件用最小 TE.dat / aims.out / mol.log /
results 字典把这些分支逐个钉住。

每个用例都对应 ``_eval/mutation.md`` 里一条或多条存活变异体。
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from smj.junction.independent_check import l0_l1_l2, parse_te
from smj.junction.validate import validate_junction_geometry, validate_junction_run

TE_HEADER = "#   E [Hartree]       E-EF [eV]       T(E) per spin"


def _write_te(path: Path, rows, *, efermi: float | None = None) -> Path:
    lines = ["#non-spin-polarized calculation"]
    if efermi is None:
        lines.append("#bias = 0.000000 V")
    else:
        lines.append("#bias = 0.000000 V    efermi = %.12f" % efermi)
    lines.append(TE_HEADER)
    for e_ev, trans in rows:
        lines.append(" 0.0000000000  %+.8f  %.10E" % (e_ev, trans))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _rows(n: int, half_width: float = 2.5, trans: float = 0.5):
    step = 2.0 * half_width / (n - 1)
    return [(-half_width + i * step, trans) for i in range(n)]


def _check(verdict: dict, name: str) -> dict:
    hits = [c for c in verdict["checks"] if c["name"] == name]
    assert len(hits) == 1, (name, [c["name"] for c in verdict["checks"]])
    return hits[0]


def _write_geometry(run_dir: Path, atoms) -> Path:
    lines = ["atom  %.6f  %.6f  %.6f  %s" % (x, y, z, el) for x, y, z, el in atoms]
    path = run_dir / "geometry.in"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# ① 独立积分复核（L41 点数下限、L67 管线矩阵键、L71 results.json 回退路径）
# ---------------------------------------------------------------------------

def test_independent_recheck_accepts_exactly_fifty_points(workdir: Path):
    te = _write_te(workdir / "TE.dat", _rows(50))
    ind = l0_l1_l2(parse_te(te), 300.0)
    results = {"junction": {"points": 50, "L0": ind["L0"],
                            "L1": ind["L1"], "L2": ind["L2"]}}

    check = _check(validate_junction_run(workdir, results=results),
                   "independent_recheck")
    assert check["passed"] is True
    assert check["value"] == 50
    assert "独立 Simpson 复核一致" in check["detail"]
    assert "50 点" in check["detail"]


def test_independent_recheck_reads_junction_analyze_results_json(workdir: Path):
    run = workdir / "run"
    (run / "aitranss_te").mkdir(parents=True)
    te = _write_te(run / "aitranss_te" / "TE.dat", _rows(50))
    ind = l0_l1_l2(parse_te(te), 300.0)
    (run / "junction_analyze").mkdir()
    (run / "junction_analyze" / "results.json").write_text(
        json.dumps({"junction": {"L0": ind["L0"], "L1": ind["L1"],
                                 "L2": ind["L2"]}}),
        encoding="utf-8",
    )

    check = _check(validate_junction_run(run), "independent_recheck")
    assert check["passed"] is True
    assert "独立 Simpson 复核一致" in check["detail"]


def test_fewer_than_fifty_points_is_not_judged(workdir: Path):
    _write_te(workdir / "TE.dat", _rows(49))
    check = _check(validate_junction_run(workdir), "independent_recheck")
    assert check.get("applicable") is False
    assert "谱点过少" in check["detail"]


# ---------------------------------------------------------------------------
# ② 开壳层协议（L147 缺自旋分布证据文案、L152 physics=False 标记）
# ---------------------------------------------------------------------------

def test_open_shell_protocol_lists_missing_spin_evidence(workdir: Path):
    results = {"junction": {"spin": {"channels": 1}, "points": 50}}

    check = _check(
        validate_junction_run(workdir, multiplicity=3, extra_outputs=(),
                              results=results),
        "open_shell_protocol",
    )
    assert check["passed"] is False
    assert check["physics"] is False
    assert (
        "transport.extra_outputs 未含 hirshfeld 或 spin_density(缺自旋分布证据)"
        in check["detail"]
    )


def test_open_shell_protocol_complete_is_engineering_only(workdir: Path):
    results = {"junction": {"spin": {"channels": 2}, "points": 50}}
    check = _check(validate_junction_run(workdir, multiplicity=3,
                                         extra_outputs=("spin_density",),
                                         results=results),
                   "open_shell_protocol")
    assert check["passed"] is True
    assert check["physics"] is False
    assert "spin_density" in check["detail"]


# ---------------------------------------------------------------------------
# ③ TE 表头 efermi 与 7 点免责（L250 `in` 判断、L272 anchors_disclaimer 的 value）
# ---------------------------------------------------------------------------

def test_efermi_taken_from_te_header(workdir: Path):
    _write_te(workdir / "TE.dat", _rows(50), efermi=-0.123456)

    check = _check(validate_junction_run(workdir), "efermi_source")
    assert check["passed"] is True
    assert abs(check["value"] + 0.123456) < 1e-9
    assert "efermi 取自 TE.dat 表头" in check["detail"]


def test_te_header_without_efermi_warns(workdir: Path):
    _write_te(workdir / "TE.dat", _rows(50))

    check = _check(validate_junction_run(workdir), "efermi_source")
    assert check["severity"] == "warn"
    assert check["passed"] is False
    assert "表头无 efermi" in check["detail"]


def test_seven_point_sample_carries_disclaimer_value(workdir: Path):
    _write_te(workdir / "TE.dat", _rows(7, half_width=0.3))
    results = {"junction": {"points": 7}}

    check = _check(validate_junction_run(workdir, results=results),
                   "anchors_disclaimer")
    assert check["value"] is True
    assert "示例 7 点样本" in check["detail"]


# ---------------------------------------------------------------------------
# ④ 建结几何：Al 元素键长下限（L320）、缺失产物返回字典的键（L400）
# ---------------------------------------------------------------------------

def test_aluminium_overlap_uses_covalent_floor(workdir: Path):
    _write_geometry(workdir, [
        (0.0, 0.0, 0.0, "Al"),
        (0.1, 0.0, 0.0, "Al"),
        (-5.0, 0.0, 0.0, "Au"),
        (5.0, 0.0, 0.0, "Au"),
    ])
    metadata = {
        "left_surface_indices": [3],
        "right_surface_indices": [4],
        "left_linker_index": 1,
        "right_linker_index": 2,
        "left_tip_index": 3,
        "right_tip_index": 4,
    }

    report = validate_junction_geometry(workdir, metadata=metadata)
    contacts = [c for c in report["checks"] if c["name"] == "junction_geom_contacts"]
    assert contacts and contacts[0]["passed"] is False
    assert contacts[0]["value"][0]["elements"] == "Al-Al"


def test_missing_geometry_and_metadata_return_warning_count(workdir: Path):
    missing_inputs = validate_junction_geometry(workdir)
    assert missing_inputs["passed"] is False
    assert missing_inputs["warnings"] == 0
    assert missing_inputs["errors"] == 1
    assert missing_inputs["checks"][0]["name"] == "junction_geom_inputs"

    _write_geometry(workdir, [(0.0, 0.0, 0.0, "Au")])
    missing_meta = validate_junction_geometry(workdir)
    assert missing_meta["warnings"] == 0
    assert missing_meta["errors"] == 1
    assert missing_meta["checks"][0]["name"] == "junction_geom_metadata"


# ---------------------------------------------------------------------------
# ⑤ 侧别/定向（L483 左侧索引 1、L491 锚定连线 basis 文案）
# ---------------------------------------------------------------------------

def test_left_surface_index_one_on_the_wrong_side_is_flagged(workdir: Path):
    _write_geometry(workdir, [
        (0.0, 0.0, 5.0, "Au"),     # 1: 左表面，但落在 +z 一侧
        (0.0, 0.0, -6.0, "Au"),    # 2
        (0.0, 0.0, -4.0, "Au"),    # 3
        (0.0, 0.0, -2.0, "Au"),    # 4
        (0.0, 0.0, 2.0, "Au"),     # 5
        (0.0, 0.0, 4.0, "Au"),     # 6
        (0.0, 0.0, 6.0, "Au"),     # 7
    ])
    metadata = {
        "left_surface_indices": [1],
        "right_surface_indices": [7],
        "left_electrode_indices": [2, 3, 4],
        "right_electrode_indices": [5, 6, 7],
    }

    report = validate_junction_geometry(workdir, metadata=metadata)
    side = [c for c in report["checks"]
            if c["name"] == "junction_geom_surface_side"][0]
    assert side["passed"] is False
    assert side["value"]["wrong"] == [1]
    assert "错误一侧" in side["detail"]


def test_linker_axis_error_names_the_linker_basis(workdir: Path):
    _write_geometry(workdir, [
        (0.0, 0.0, -2.0, "S"),     # 1: 左锚定
        (0.0, 0.0, 2.0, "S"),      # 2: 右锚定
        (0.0, 0.0, 3.3, "Au"),     # 3: 左表面（+ 侧 = 错误一侧）
        (0.0, 0.0, -3.3, "Au"),    # 4: 右表面（- 侧 = 错误一侧）
    ])
    metadata = {
        "left_surface_indices": [3],
        "right_surface_indices": [4],
        "left_linker_index": 1,
        "right_linker_index": 2,
    }

    report = validate_junction_geometry(workdir, metadata=metadata)
    side = [c for c in report["checks"]
            if c["name"] == "junction_geom_surface_side"][0]
    assert side["passed"] is False
    assert "由锚定原子连线定向" in side["detail"]


# ---------------------------------------------------------------------------
# ⑥ 电极延伸量（L601 And->Or：只数电极元素、排除 tip）
# ---------------------------------------------------------------------------

def test_electrode_extent_counts_only_electrode_atoms(workdir: Path):
    _write_geometry(workdir, [
        (0.0, 0.0, -1.0, "S"),     # 1: 左锚定
        (0.0, 0.0, -6.0, "Au"),    # 2
        (0.0, 0.0, -4.0, "Au"),    # 3
        (0.0, 0.0, -2.0, "Au"),    # 4: 左 tip
        (0.0, 0.0, 1.0, "S"),      # 5: 右锚定
        (0.0, 0.0, 2.0, "Au"),     # 6
        (0.0, 0.0, 4.0, "Au"),     # 7
        (0.0, 0.0, 6.0, "Au"),     # 8: 右 tip
        (0.0, 0.0, 20.0, "C"),     # 9: 非电极元素，绝不能计入延伸量
    ])
    metadata = {
        "left_surface_indices": [4],
        "right_surface_indices": [8],
        "left_tip_index": 4,
        "right_tip_index": 8,
        "left_electrode_indices": [2, 3, 4],
        "right_electrode_indices": [6, 7, 8],
        "left_linker_index": 1,
        "right_linker_index": 5,
    }

    report = validate_junction_geometry(workdir, metadata=metadata)
    extent = [c for c in report["checks"]
              if c["name"] == "junction_geom_electrode_extent"]
    assert extent, [c["name"] for c in report["checks"]]
    assert extent[0]["value"] == {"left": 6.0, "right": 4.0}


# ---------------------------------------------------------------------------
# ⑦ Gaussian 路径（mol.log 正常结束/虚频）与 TE 不可解析
# ---------------------------------------------------------------------------

def test_gaussian_imaginary_frequency_is_an_error(workdir: Path):
    (workdir / "mol.log").write_text(
        "Normal termination of Gaussian 16\n"
        "Frequencies -- -12.50 10.00 22.00\n",
        encoding="utf-8",
    )

    check = _check(validate_junction_run(workdir), "gaussian_no_imaginary")
    assert check["passed"] is False
    assert check["severity"] == "error"
    assert check["value"] == [-12.5]


def test_gaussian_without_imaginary_frequency_passes(workdir: Path):
    (workdir / "mol.log").write_text(
        "Normal termination of Gaussian 16\nFrequencies -- 10.00 22.00\n",
        encoding="utf-8",
    )
    check = _check(validate_junction_run(workdir), "gaussian_no_imaginary")
    assert check["passed"] is True
    assert check["value"] == 0


def test_unparseable_te_is_an_error(workdir: Path):
    (workdir / "TE.dat").write_text("not a table\n", encoding="utf-8")
    check = _check(validate_junction_run(workdir), "aitranss_te")
    assert check["passed"] is False
    assert check["severity"] == "error"
    assert "TE.dat 无法解析" in check["detail"]

def test_right_surface_index_one_on_the_wrong_side_is_flagged(workdir: Path):
    """L483 的右过滤同样要覆盖索引 1（变异体把 1 改成 2 时它会漏判）。"""
    _write_geometry(workdir, [
        (0.0, 0.0, -5.0, "Au"),    # 1: 右表面，但落在 -z 一侧
        (0.0, 0.0, -6.0, "Au"),    # 2
        (0.0, 0.0, -4.0, "Au"),    # 3
        (0.0, 0.0, -2.0, "Au"),    # 4: 左表面（- 侧，正确）
        (0.0, 0.0, 2.0, "Au"),     # 5
        (0.0, 0.0, 4.0, "Au"),     # 6
        (0.0, 0.0, 6.0, "Au"),     # 7
    ])
    metadata = {
        "left_surface_indices": [4],
        "right_surface_indices": [1],
        "left_electrode_indices": [2, 3, 4],
        "right_electrode_indices": [5, 6, 7],
    }

    report = validate_junction_geometry(workdir, metadata=metadata)
    side = [c for c in report["checks"]
            if c["name"] == "junction_geom_surface_side"][0]
    assert side["passed"] is False
    assert side["value"]["wrong"] == [1]


def test_extent_requires_right_linker_index_one(workdir: Path):
    """L595 的右边界同样要覆盖索引 1（lk=2/rk=1 时延伸量必须仍被报告）。"""
    _write_geometry(workdir, [
        (0.0, 0.0, 1.0, "S"),      # 1: 右锚定
        (0.0, 0.0, -1.0, "S"),     # 2: 左锚定
        (0.0, 0.0, -6.0, "Au"),    # 3
        (0.0, 0.0, -4.0, "Au"),    # 4
        (0.0, 0.0, -2.0, "Au"),    # 5: 左 tip / 左表面
        (0.0, 0.0, 2.0, "Au"),     # 6
        (0.0, 0.0, 4.0, "Au"),     # 7
        (0.0, 0.0, 6.0, "Au"),     # 8: 右 tip / 右表面
    ])
    metadata = {
        "left_surface_indices": [5],
        "right_surface_indices": [8],
        "left_linker_index": 2,
        "right_linker_index": 1,
        "left_tip_index": 5,
        "right_tip_index": 8,
        "left_electrode_indices": [3, 4, 5],
        "right_electrode_indices": [6, 7, 8],
    }

    report = validate_junction_geometry(workdir, metadata=metadata)
    extent = [c for c in report["checks"]
              if c["name"] == "junction_geom_electrode_extent"]
    assert extent, [c["name"] for c in report["checks"]]
    assert extent[0]["value"] == {"left": 6.0, "right": 4.0}
