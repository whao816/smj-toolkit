"""C4/C5/C6：判据余量、最脆弱闸门、报告行（2026-12-09）。

判定只回答"过/不过"，不回答"差多少"。这里钉住三件事：

1. **24 条判据每条都必须给出显式余量状态**（computed / no_value /
   no_margin / no_band），不许留空——留空会被读者当成"没有风险"。
2. 余量不参与归约：加了 margin 字段之后 physics_verdict 的结论一字不变。
3. az 的 ``g_in_theory_band`` 报出"距上界 0.40 G0 还有 0.019 G0 / 4.99%"，
   这是验收里点名的那个数。
"""

from __future__ import annotations

from smj.junction.criteria import (
    CRITERIA,
    MARGIN_STATUSES,
    annotate_margins,
    criterion_margin,
    margin_summary,
    nearest_flip,
    physics_verdict,
)
from smj.report import _flip_row


def _check(name, value, passed):
    return {"name": name, "value": value, "passed": passed,
            "severity": "warn", "applicable": True}


def test_every_criterion_reports_explicit_status():
    for spec in CRITERIA:
        margin = criterion_margin(spec["name"], 1.0)
        assert margin["status"] in MARGIN_STATUSES, spec["name"]


def test_az_distance_to_upper_bound():
    """az 的 G/G0=0.381，上界 0.40 -> 余 0.019 G0，再增 4.99% 翻面。"""
    margin = criterion_margin("g_in_theory_band", 0.381)
    assert margin["status"] == "computed"
    assert margin["side"] == "upper"
    assert margin["unit"] == "G/G0"
    assert abs(margin["margin"] - 0.019) < 1e-12
    assert abs(margin["relative"] - 0.019 / 0.381) < 1e-12


def test_modes_inside_below_above():
    # seebeck_sign: above 0 —— 余量就是数值本身, 相对变化 100%
    above = criterion_margin("seebeck_sign", 33.8)
    assert above["side"] == "lower"
    assert above["margin"] == 33.8
    assert above["unit"] == "µV/K"
    # grid_independence: below 0.01% —— 0.004% 还剩 0.006%
    below = criterion_margin("grid_independence", 0.004)
    assert below["side"] == "upper"
    assert abs(below["margin"] - 0.006) < 1e-12
    # au_s_bond: inside [2.40, 2.44]
    inside = criterion_margin("au_s_bond", 2.60)
    assert inside["side"] == "upper"
    assert abs(inside["margin"] - (-0.16)) < 1e-12
    assert inside["relative"] < 0


def test_missing_value_is_explicit_not_zero():
    # 布尔/存在性判据：没有"距离"可言
    assert criterion_margin("te_present", None)["status"] == "no_band"
    # 有声子口径但 emitter 不传数值
    assert criterion_margin("ph_acoustic_limit", None)["status"] == "no_value"
    # 计数型判据：有 band 但未归类口径（显式，不是"余量 0"）
    assert criterion_margin("ph_imaginary_modes", None)["status"] == "no_margin"
    # 缺值不是"余量 0"：status 明确, 且不给出 margin 数字
    assert "margin" not in criterion_margin("ph_acoustic_limit", None)


def test_annotate_does_not_mutate_input():
    checks = [_check("g_in_theory_band", 0.381, True)]
    annotated = annotate_margins(checks)
    assert "margin" not in checks[0]
    assert annotated[0]["margin"]["status"] == "computed"
    assert len(margin_summary(annotated)) == len(MARGIN_STATUSES)


def test_nearest_flip_picks_smallest_relative():
    checks = annotate_margins([
        _check("g_in_theory_band", 0.381, True),      # 4.99%
        _check("au_s_bond", 2.42, True),              # 0.83%
    ])
    flip = nearest_flip(checks)
    assert flip["name"] == "au_s_bond"
    assert abs(flip["relative"]) < abs(0.05)


def test_nearest_flip_skips_non_applicable_and_non_physics():
    skipped = _check("au_s_bond", 2.10, False)
    skipped["applicable"] = False
    engineering = _check("ph_acoustic_limit", 1.0, True)
    engineering["physics"] = False
    flip = nearest_flip(annotate_margins([skipped, engineering]))
    assert flip is None


def test_verdict_unchanged_by_margins():
    """余量只加字段, 不改结论。"""
    base = [
        {"name": "seebeck_sign", "value": 33.8, "passed": True,
         "severity": "error", "applicable": True},
        {"name": "au_s_bond", "value": 2.30, "passed": False,
         "severity": "warn", "applicable": True},
    ]
    verdict = physics_verdict(base)
    assert verdict["physics_verdict"] == "inconclusive"
    assert verdict["inconclusive_criteria"] == ["au_s_bond"]
    assert verdict["nearest_flip"]["name"] == "au_s_bond"
    assert verdict["nearest_flip"]["passed"] is False


def test_verdict_passed_still_passed():
    verdict = physics_verdict([_check("g_in_theory_band", 0.20, True)])
    assert verdict["physics_verdict"] == "passed"
    assert verdict["nearest_flip"]["name"] == "g_in_theory_band"


def test_empty_checks_carries_margin_keys():
    verdict = physics_verdict([])
    assert verdict["nearest_flip"] is None
    assert verdict["margin_summary"]["computed"] == 0


def test_flip_row_passing_and_failing():
    passing = _flip_row({"name": "g_in_theory_band", "passed": True,
                         "margin": 0.019, "relative": 0.0499,
                         "unit": "G/G0", "side": "upper"})
    assert "距上界" in passing and "5.0%" in passing and "增" in passing
    failing = _flip_row({"name": "au_s_bond", "passed": False,
                         "margin": -0.1, "relative": -0.041,
                         "unit": "Å", "side": "lower"})
    assert "已越过下界" in failing and "当前未过" in failing
    assert _flip_row(None) is None
