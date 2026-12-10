"""不确定度预算（可信度开发计划 C1）。

锁六件事：

* Richardson 在已知二阶收敛的构造序列上把观测阶解回 2、外推回到真值；
* 加密比不恒定 / 序列不单调 / 相邻两档相同 —— 都不许硬报 GCI，
  必须降级 ``two_level_rect`` 并写明原因（D6）；
* 两档矩形分布 ``u = |Δ|/(2√3)``；
* A 类合成跳过 ``not_assessed``（缺数据不是 0）；
* ``budget`` 把 B 类放进 ``type_b`` 且不进 ``u_combined``，缺数据的轴写
  ``not_assessed``；
* CLI ``smj budget`` 落 ``uncertainty.json``。

这里只查*结构*对不对，不查数值好不好——后者要真实体系的物理判断。
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import pytest

from smj.uncertainty import (
    ProtocolMismatch,
    SCHEMA,
    assert_same_protocol,
    budget,
    combine_type_a,
    richardson,
    two_level_rect,
)

EF_HARTREE = -0.188452434085


def _spectrum(n: int = 201, center: float = 0.30, width: float = 0.15,
              amplitude: float = 0.6, baseline: float = 0.05,
              span: float = 1.0):
    rows = []
    for i in range(n):
        e = -span + 2.0 * span * i / (n - 1)
        t = amplitude * math.exp(-((e - center) / width) ** 2) + baseline
        rows.append((EF_HARTREE + e, e, t))
    return rows


def _write(path: Path, rows) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# bias = 0.000000 V efermi = %.12f H" % EF_HARTREE]
    lines += ["%.10f %.10f %.10e" % row for row in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _make_run(root: Path, name: str = "run", **kwargs) -> Path:
    run = root / name
    _write(run / "aitranss_te" / "TE.dat", _spectrum(**kwargs))
    return run


def test_two_level_rect_is_rectangular_uncertainty() -> None:
    result = two_level_rect(1.0, 1.2)
    assert result["method"] == "two_level_rect"
    assert result["delta"] == pytest.approx(0.2)
    assert result["u"] == pytest.approx(0.2 / (2.0 * math.sqrt(3.0)))


def test_richardson_recovers_second_order() -> None:
    truth, amplitude = 1.0, 0.4
    values = [truth + amplitude * (2.0 ** (-2.0 * i)) for i in (0, 1, 2)]
    result = richardson(values, ratios=(2.0, 2.0))
    assert result["method"] == "richardson"
    assert result["derived_order"] == pytest.approx(2.0, rel=1e-6)
    assert result["extrapolated"] == pytest.approx(truth, rel=1e-6)
    # GCI 是正的不确定度，而"相邻两档散布"是另一个量，两者都写出来。
    assert result["u"] > 0.0
    assert result["adjacent_relative_change"] == pytest.approx(0.075 / 1.025)


def test_richardson_refuses_non_constant_ratio() -> None:
    result = richardson([1.4, 1.1, 1.025], ratios=(2.0, 3.0))
    assert result["method"] == "two_level_rect"
    assert "加密比不恒定" in result["reason"]


def test_richardson_refuses_flat_sequence() -> None:
    result = richardson([1.0, 1.0, 1.0], ratios=(2.0, 2.0))
    assert result["method"] == "two_level_rect"
    assert "相邻两档数值相同" in result["reason"]


def test_richardson_refuses_non_monotone() -> None:
    result = richardson([1.0, 1.1, 1.05], ratios=(2.0, 2.0))
    assert result["method"] == "two_level_rect"
    assert "不单调" in result["reason"]


def test_richardson_stops_at_noise_floor() -> None:
    # 三档差 1e-12：真实数据上会让观测阶算出 p≈10 这种噪声值。
    result = richardson([1.0, 1.0 + 1e-12, 1.0 + 1.5e-12], ratios=(2.0, 2.0))
    assert result["method"] == "below_resolution"
    assert result["gci"] is None
    assert result["u"] > 0.0


def test_combine_type_a_ignores_not_assessed() -> None:
    terms = [
        {"status": "assessed", "u": 0.01},
        {"status": "assessed", "u": 0.02},
        {"status": "not_assessed", "reason": "没测"},
        {"status": "assessed", "u": None},
    ]
    assert combine_type_a(terms) == pytest.approx(math.sqrt(0.01 ** 2 + 0.02 ** 2))


def test_assert_same_protocol_rejects_mixed() -> None:
    assert assert_same_protocol([{"name": "a", "protocol_sha256": "x"}]) == "x"
    assert assert_same_protocol([{"name": "a"}]) is None
    with pytest.raises(ProtocolMismatch, match="跨协议不允许合成"):
        assert_same_protocol([
            {"name": "light", "protocol_sha256": "aaa"},
            {"name": "tight", "protocol_sha256": "bbb"},
        ])


def test_budget_keeps_two_columns_apart(workdir: Path) -> None:
    run = _make_run(workdir, "run")
    variant = workdir / "variant"
    (variant / "junction_analyze").mkdir(parents=True)
    (variant / "junction_analyze" / "results.json").write_text(
        json.dumps({"log10_G_over_G0_like": -0.70}), encoding="utf-8")

    result = budget(run, variants=[variant])

    # A 栏：E_F 对齐有数，k 点没有数据必须如实标 not_assessed。
    names = {term["name"]: term for term in result["type_a"]["terms"]}
    assert names["fermi_alignment"]["status"] == "assessed"
    assert names["k_points"]["status"] == "not_assessed"
    assert "u" not in names["k_points"]

    # B 栏：基组单向带出现，且不参与 u_combined。
    basis = next(t for t in result["type_b"]["terms"] if t["name"] == "basis_set")
    assert basis["status"] == "assessed"
    assert "u" not in basis
    assert basis["band"]["low"] <= basis["band"]["high"]

    a_only = combine_type_a(result["type_a"]["terms"])
    assert result["type_a"]["u_combined"] == pytest.approx(a_only)


def test_budget_marks_every_missing_axis(workdir: Path) -> None:
    run = _make_run(workdir, "run")
    result = budget(run)
    status = {t["name"]: t["status"] for t in result["type_a"]["terms"]}
    status.update({t["name"]: t["status"] for t in result["type_b"]["terms"]})
    for name in ("k_points", "siesta_quadrature", "basis_set",
                 "cluster_size", "functional", "anchoring_chemistry"):
        assert status[name] == "not_assessed", name
    assert result["schema"] == SCHEMA
    assert json.dumps(result, allow_nan=False)


def test_cli_budget_writes_artifact(workdir: Path) -> None:
    from smj import cli

    run = _make_run(workdir, "run")
    args = argparse.Namespace(
        run=str(run), variant=None, kconv=None, temperature=300.0,
        alignment_ev=0.01, output=None, json=True, quiet=True, debug=False)
    assert cli.cmd_budget(args) == cli.EXIT_OK

    out = run / "junction_analyze" / "uncertainty.json"
    assert out.is_file()
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["schema"] == SCHEMA
    assert data["type_a"]["u_combined"] > 0.0

def test_richardson_always_reports_derived_order() -> None:
    """所有分支都要带 derived_order 键（值可为 None）。

    2026-12-10 发现：below_resolution 与三处 two_level_rect 降级分支返回的
    dict 缺这个键，调用方按下标取会 KeyError。
    """
    from smj.uncertainty import richardson

    cases = [
        ([1.0, 2.0, 3.0], [2.0, 2.0]),              # 观测阶 p<=0 → 两档
        ([1.0, 2.0, 4.0], [1.6, 1.4]),              # 加密比不恒定 → 两档
        ([1.0, 1.0, 2.0], [2.0, 2.0]),              # 相邻两档相同 → 两档
        ([1.0, 2.0, 1.0], [2.0, 2.0]),              # 变号 → 两档
        ([1.0, 1.0000001, 1.0000002], [2.0, 2.0]),  # 噪声底
        ([1.0, 1.5, 1.75], [2.0, 2.0]),             # 正常 Richardson
    ]
    for values, ratios in cases:
        result = richardson(values, ratios=ratios)
        assert "derived_order" in result, (result["method"], values)
