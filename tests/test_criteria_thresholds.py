"""判据阈值与单位的契约（变异测试存活体的主要来源）。

2026-12-09 变异测试：``junction/criteria.py`` 18 个变异体存活 10 个，集中在
常量阈值（19.5 meV / 95% / 0.25 kBT）与注册表字符串；``junction/landauer.py``
存活 14 个，集中在单位换算与常数（k_B、h、50 K 窗口）。本文件把"常量值 +
它改变时的可观察行为"一起钉住，而不是只断言常量本身。
"""
from __future__ import annotations

import math

import pytest

from smj.junction import criteria as C
from smj.junction import landauer as L


def _te(path, rows):
    lines = [
        "#non-spin-polarized calculation",
        "#bias = 0.000000 V    efermi = 0.000000000000 H",
        "#   E [Hartree]       E-EF [eV]       T(E) per spin",
    ]
    for e_ev, t in rows:
        lines.append("  0.0000000000  %+.8f  %.10E" % (e_ev, t))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _checks(run_dir, **kwargs):
    return {c["name"]: c for c in C.evaluate_run_criteria(run_dir, **kwargs)}


WIDE = [(e / 100.0, 0.5) for e in range(-500, 501)]
NARROW = [(-0.0002, 0.5), (-0.0001, 0.5), (0.0, 0.5), (0.0001, 0.5), (0.0002, 0.5)]
ONE_SIDED = [(e / 100.0, 0.5) for e in range(1, 501)]
SPARSE = [(-5.0, 0.5), (5.0, 0.5)]
ASYMMETRIC = [(e / 100.0, 0.5 if e < 0 else 0.05) for e in range(-500, 501)]


# --- 常量阈值 --------------------------------------------------------------- #
def test_threshold_constants_are_pinned():
    assert C.AU_PHONON_BAND_TOP_MEV == 19.5
    assert C.PH_IMAGINARY_TOL_CM1 == -10.0
    assert C.AU_S_BOND_BAND == (2.40, 2.44)
    assert C.MIN_THERMAL_COVERAGE == 0.95
    assert C.MIN_QUADRATURE_RATIO == 0.95
    assert C.MAX_FERMI_MOMENT_KBT == 0.25


def test_registry_bands_reference_the_constants():
    bands = {c["name"]: c.get("band") for c in C.CRITERIA}
    assert bands["te_thermal_window_coverage"] == [C.MIN_THERMAL_COVERAGE, 1.0]
    assert bands["te_fermi_quadrature"] == [C.MIN_QUADRATURE_RATIO, 1.05]
    assert bands["ph_imaginary_modes"] == [C.PH_IMAGINARY_TOL_CM1, None]
    assert bands["g_in_theory_band"] == [0.03, 0.40]


def test_landauer_unit_constants_are_pinned():
    # 单位换算改了不会报错，只会让 S/κ/ZT 静默错一个数量级，所以钉死。
    assert L.KB_EV_PER_K == 8.6173324e-5
    assert L.H_EV_S == 4.135667662e-15
    assert L.FERMI_WINDOW_KBT == 4.0


# --- 注册表契约 ------------------------------------------------------------- #
def test_criteria_registry_has_exactly_the_documented_names():
    names = [c["name"] for c in C.CRITERIA]
    assert len(names) == 24
    assert set(names) == {
        "gaussian_no_imaginary", "scf_converged", "te_present", "grid_independence",
        "electrodes_disjoint", "au_s_bond", "t_ef_resonance_attribution",
        "g_in_theory_band", "seebeck_sign", "te_window_covers_efermi",
        "te_thermal_window_coverage", "te_fermi_quadrature", "k_e_zt_order",
        "spin_channel_consistency", "ph_transmission_present", "ph_relax_converged",
        "ph_band_top_zero", "ph_quantum_bound", "ph_acoustic_limit",
        "ph_asr_residual", "ph_fc_symmetry", "ph_imaginary_modes",
        "ph_lead_cell_match", "ph_grid_independence",
    }


def test_emitters_for_the_four_previously_unwired_criteria():
    emitters = {c["name"]: c.get("emitter") for c in C.CRITERIA}
    assert emitters["scf_converged"] == "validate"
    assert emitters["au_s_bond"] == "validate"
    assert emitters["electrodes_disjoint"] == "stage_collect"
    assert emitters["grid_independence"] == "manual"


def test_expected_resonance_channels_are_pinned():
    ch = {k: v.get("channel") for k, v in C.EXPECTED_RESONANCE.items()}
    assert ch == {
        "Au-BDT-Au": "HOMO",
        "Au-(4,4'-bipyridine)-Au": "LUMO",
        "Au-(2,6-azulenedithiol)-Au": "HOMO",
        "Au-alkane-dithiol-Au": None,
        "Au-(1,4-diaminobenzene)-Au": "HOMO",
    }


# --- 覆盖 / 求积行为 -------------------------------------------------------- #
def test_wide_window_passes_coverage_and_quadrature(workdir):
    _te(workdir / "wide" / "TE.dat", WIDE)
    checks = _checks(workdir / "wide")
    coverage = checks["te_thermal_window_coverage"]
    assert coverage["passed"] is True and not coverage.get("missing")
    assert coverage["value"] == pytest.approx(1.0)
    assert "门限 0.95" in coverage["detail"]
    quadrature = checks["te_fermi_quadrature"]
    assert quadrature["passed"] is True
    assert "门限 0.95" in quadrature["detail"]
    assert "门限 ±0.25" in quadrature["detail"]


def test_narrow_window_is_missing_evidence_not_failure(workdir):
    _te(workdir / "narrow" / "TE.dat", NARROW)
    coverage = _checks(workdir / "narrow")["te_thermal_window_coverage"]
    assert coverage["passed"] is False
    assert coverage["missing"] is True          # 证据不足 -> inconclusive
    assert "覆盖不足" in coverage["detail"]
    assert "门限 0.95" in coverage["detail"]


def test_window_that_does_not_cross_efermi_is_a_real_failure(workdir):
    _te(workdir / "one_side" / "TE.dat", ONE_SIDED)
    window = _checks(workdir / "one_side")["te_window_covers_efermi"]
    assert window["passed"] is False
    assert not window.get("missing")           # 判 failed，不是证据不足
    assert "**未跨越**" in window["detail"]
    assert "整窗在 E_F 一侧" in window["detail"]


def test_sparse_grid_is_missing_evidence(workdir):
    _te(workdir / "sparse" / "TE.dat", SPARSE)
    quadrature = _checks(workdir / "sparse")["te_fermi_quadrature"]
    assert quadrature["passed"] is False
    assert quadrature["missing"] is True
    assert "内 0 个采样点" in quadrature["detail"]
    assert "网格不足以分辨费米窗" in quadrature["detail"]


def test_constant_spectrum_g_sign_and_band_string(workdir):
    _te(workdir / "wide" / "TE.dat", WIDE)
    check = _checks(workdir / "wide")["g_in_theory_band"]
    assert check["passed"] is False
    assert check["applicable"] is False          # 体系族未知：只记录，不作闸门
    assert check["value"] == pytest.approx(0.5, rel=1e-6)
    assert "带 0.03-0.40" in check["detail"]
    assert "不适用(体系族未知" in check["detail"]


# --- Landauer 单位契约 ------------------------------------------------------ #
def test_seebeck_and_thermal_units_follow_the_moment_formulas(workdir):
    path = workdir / "te" / "TE.dat"
    _te(path, ASYMMETRIC)
    res = L.analyze_te(path, temperature=300.0)
    T = 300.0
    assert res["S_uV_per_K"] == pytest.approx(
        1e6 * (-res["L1"] / (res["L0"] * T)), rel=1e-9)
    assert res["k_e_pW_per_K"] == pytest.approx(
        1.60217733e-7 * (res["L2"] - res["L1"] ** 2 / res["L0"]) * 2
        / (L.H_EV_S * T), rel=1e-9)
    assert res["ZT_electronic"] == pytest.approx(
        1.0 / ((res["L0"] * res["L2"]) / (res["L1"] ** 2) - 1.0), rel=1e-9)
    assert res["log10_G_over_G0_like"] == pytest.approx(
        math.log10(res["L0"]), rel=1e-9)
    assert res["S_uV_per_K"] > 0            # 左通道更强 -> p 型符号
    assert res["k_e_pW_per_K"] > 0
    assert res["ZT_electronic"] > 0


def test_constant_spectrum_has_no_seebeck_moment(workdir):
    path = workdir / "te" / "TE.dat"
    _te(path, WIDE)
    res = L.analyze_te(path, temperature=300.0)
    assert res["L0"] == pytest.approx(0.5, rel=1e-6)
    assert abs(res["L1"]) < 1e-6
    assert abs(res["S_uV_per_K"]) < 1e-2
