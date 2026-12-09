"""landauer 解析/求积边界（2026-12-09 变异测试存活体：L38/L61/L67/L102/L202/L208/L231/L272）。"""
from __future__ import annotations

import math

import pytest

from smj.junction import landauer as L


def _te(path, rows, header=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    if header:
        lines.append(header)
    lines.extend(" ".join(str(x) for x in row) for row in rows)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# ---- 表头/列数 ---------------------------------------------------------

def test_single_channel_header_rejects_four_columns(workdir):
    path = _te(workdir / "TE.dat",
               [("1.0", "0.0", "0.5", "0.5")],
               header="#   T(E) per spin")
    with pytest.raises(ValueError, match="有 4 列，需要 3 列"):
        L.read_te(path)


def test_conflicting_headers_are_rejected(workdir):
    path = workdir / "TE.dat"
    path.write_text(
        "# non-spin-polarized calculation\n"
        "# spin-polarized calculation\n"
        "1.0 0.0 0.5\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="表头与已有列数矛盾"):
        L.read_te(path)


def test_header_declares_single_channel(workdir):
    path = _te(workdir / "TE.dat",
               [("1.0", "0.0", "0.5"), ("2.0", "0.1", "0.6")],
               header="#   T(E) per spin")
    rows, channels = L.read_te_channels(path)
    assert channels == 1
    assert rows[0] == pytest.approx((1.0, 0.0, 0.5, 0.5))


def test_dual_channel_te_uses_channel_mean(workdir):
    path = _te(workdir / "TE.dat",
               [("1.0", "0.0", "0.2", "0.8"), ("2.0", "0.1", "0.4", "0.6")],
               header="# spin-polarized calculation")
    rows = L.read_te(path)
    assert rows[0] == pytest.approx((1.0, 0.0, 0.5))
    assert rows[1] == pytest.approx((2.0, 0.1, 0.5))


# ---- 数值/行数错误文案 ------------------------------------------------

def test_not_enough_rows_message(workdir):
    path = _te(workdir / "TE.dat", [("1.0", "0.0", "0.5")])
    with pytest.raises(ValueError) as excinfo:
        L.read_te(path)
    assert str(excinfo.value) == f"Not enough TE data in {path}"


def test_invalid_number_reports_line(workdir):
    path = _te(workdir / "TE.dat",
               [("1.0", "0.0", "0.5"), ("2.0", "0.1", "abc")])
    with pytest.raises(ValueError) as excinfo:
        L.read_te(path)
    assert str(excinfo.value) == "TE.dat 第 2 行含无效数值: 2.0 0.1 abc"


def test_non_finite_number_is_rejected(workdir):
    path = _te(workdir / "TE.dat",
               [("1.0", "0.0", "0.5"), ("2.0", "0.1", "inf")])
    with pytest.raises(ValueError, match="非有限数值"):
        L.read_te(path)


# ---- 行序 --------------------------------------------------------------

def test_energy_order_descending_and_unsorted():
    desc = [(3.0, 0.2, 0.1), (2.0, 0.1, 0.1), (1.0, 0.0, 0.1)]
    assert L.energy_order(desc) == "descending"
    assert L.energy_order([(1.0, 0.0, 0.1), (2.0, 0.2, 0.1), (3.0, 0.1, 0.1)]) == "unsorted"
    # 尾端平台：`b < a` 改 `b <= a` 会把 unsorted 误判成 descending
    assert L.energy_order([(1.0, 0.1, 0.1), (2.0, 0.0, 0.1), (3.0, 0.0, 0.1)]) == "unsorted"
    assert L.energy_order([(1.0, 0.0, 0.1), (2.0, 0.1, 0.1)]) == "ascending"


def test_descending_file_warns_and_records_order(workdir):
    path = _te(workdir / "TE.dat",
               [("2.0", "0.05", "0.3"), ("1.0", "0.0", "0.9"), ("0.0", "-0.05", "0.2")])
    res = L.analyze_te(path, temperature=300.0)
    assert res["input_energy_order"] == "descending"
    assert res["reordered"] is True
    assert "不是升序(descending)" in res["warnings"][0]


# ---- 结果字典 ----------------------------------------------------------

ANALYZE_KEYS = {
    "source", "temperature_K", "points", "L0", "L1", "L2",
    "log10_G_over_G0_like", "S_uV_per_K", "k_e_pW_per_K", "ZT_electronic",
    "fermi_nearest", "thermal_window", "fermi_quadrature", "max_transmission",
    "input_energy_order", "reordered", "negative_transmission_points", "warnings",
}


def test_analyze_te_result_key_set(workdir):
    path = _te(workdir / "TE.dat",
               [("-1.0", "-0.05", "0.2"), ("0.0", "0.0", "0.9"), ("1.0", "0.05", "0.3")])
    res = L.analyze_te(path, temperature=300.0)
    assert set(res) == ANALYZE_KEYS


def test_nearest_energy_returns_row_by_index():
    rows = [(-1.5, 0.30, 0.11), (-1.0, 0.10, 0.50)]
    assert L.nearest_energy(rows, 0.0) == {
        "E_Hartree": -1.0, "E_minus_Ef_eV": 0.10, "T": 0.50}


def test_max_transmission_uses_row_values(workdir):
    path = _te(workdir / "TE.dat",
               [("-1.0", "-0.05", "0.2"), ("0.0", "0.0", "0.9"), ("1.0", "0.05", "0.3")])
    res = L.analyze_te(path, temperature=300.0)
    assert res["max_transmission"] == {
        "E_Hartree": 0.0, "E_minus_Ef_eV": 0.0, "T": 0.9}


def test_transport_moments_non_finite_returns_none():
    out = L.transport_moments(float("nan"), 1.0, 2.0, 300.0)
    assert out == {
        "log10_G_over_G0_like": None,
        "S_uV_per_K": None,
        "k_e_pW_per_K": None,
        "ZT_electronic": None,
    }


def test_transport_moments_key_set():
    assert set(L.transport_moments(1.0, 0.1, 0.2, 300.0)) == {
        "log10_G_over_G0_like", "S_uV_per_K", "k_e_pW_per_K", "ZT_electronic"}


# ---- 负透射的物理口径 --------------------------------------------------

def test_negative_transmission_is_clamped_to_zero_before_integration(workdir):
    e = [-0.05, 0.0, 0.05, 0.07]
    t = [-0.5, 0.5, 0.5, 0.005]   # 0.005 不会被判成负透射（门限必须是 0.0）
    path = _te(workdir / "TE.dat",
               [("-1.0", e[0], t[0]), ("0.0", e[1], t[1]),
                ("1.0", e[2], t[2]), ("1.2", e[3], t[3])])
    res = L.analyze_te(path, temperature=300.0)
    w = [L.minus_fermi_derivative(x, 300.0) for x in e]
    terms = [max(tt, 0.0) * ww for tt, ww in zip(t, w)]
    expected = abs(sum(0.5 * (terms[i] + terms[i - 1]) * (e[i] - e[i - 1])
                       for i in range(1, len(e))))
    assert res["L0"] == pytest.approx(expected, rel=1e-9)
    assert res["negative_transmission_points"] == 1
    assert "有 1 个负透射值" in res["warnings"][0]
    assert res["max_transmission"]["T"] == pytest.approx(0.5)


# ---- 费米分布边界 ------------------------------------------------------

def test_fermi_does_not_short_circuit_below_fifty_kbt():
    kbt = L.KB_EV_PER_K * 300.0
    assert L.fermi(49.6 * kbt, 300.0) > 0.0
    assert L.fermi(50.5 * kbt, 300.0) == 0.0
    assert L.fermi(-50.5 * kbt, 300.0) == 1.0


def test_trapz_matches_manual_sum():
    assert L.trapz([1.0, 3.0, 5.0], [0.0, 1.0, 2.0]) == pytest.approx(6.0)
