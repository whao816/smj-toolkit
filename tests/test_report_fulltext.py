"""report.render_report 的 0.1 判定段全文契约（渲染分支不能再被字符串变异悄悄弄坏）。"""
from __future__ import annotations

from smj.report import render_report


def _manifest(verdict=None, **extra):
    man = {"run_id": "r1", "state": {}, "totals": {}, "verdict": verdict or {}}
    man.update(extra)
    return man


def _base_verdict(**overrides):
    verdict = {
        "physics_verdict": "inconclusive",
        "wording": "无法判定",
        "allowed_action": "仅记录",
        "engineering_passed": True,
        "engineering_errors": 0,
        "physics_failures": 1,
        "warnings": 0,
        "failed_criteria": [],
        "inconclusive_criteria": [],
        "missing_evidence_criteria": [],
        "unregistered_checks": [],
        "completeness": {"is_done": True},
    }
    verdict.update(overrides)
    return verdict


def test_decision_table_rows():
    text = render_report(_manifest(_base_verdict()))
    assert "| 工程判定 | 通过 |" in text
    assert "| 判据分账 | 工程错误 0 / 物理失败 1 / 警告 0 |" in text
    assert "| 完工度 | 已走完全部阶段 |" in text
    assert "| 物理判定 | 无法判定（inconclusive） |" in text
    assert "| 允许动作 | 仅记录 |" in text


def test_engineering_fallback_to_passed_and_errors():
    verdict = {
        "physics_verdict": "failed",
        "wording": "否证 H0",
        "allowed_action": "停",
        "passed": False,
        "errors": 3,
        "warnings": 1,
        "failed_criteria": ["g_in_theory_band"],
    }
    text = render_report(_manifest(verdict))
    assert "| 工程判定 | 未通过（工程错误=3） |" in text
    # 没有 physics_failures 键 -> 不渲染分账行
    assert "| 判据分账 |" not in text


def test_failed_and_missing_bullets():
    text = render_report(_manifest(_base_verdict(
        failed_criteria=["g_in_theory_band"],
        missing_evidence_criteria=["te_present"],
        unregistered_checks=["ph_unknown"],
    )))
    assert "- 否证 H0 的 error 级判据: `g_in_theory_band`" in text
    assert "- 证据缺失（无法判定, 非否证）: `te_present`" in text
    assert "- 未登记判据（未参与 H0 归约）: `ph_unknown`" in text
    assert "全部判据通过" not in text


def test_no_applicable_gate_bullet():
    text = render_report(_manifest(_base_verdict(
        inconclusive_criteria=["no_applicable_gate"])))
    assert "- 无适用族闸门（`no_applicable_gate`）：本次没有判据参与 H0 " in text
    assert "全部判据通过" not in text


def test_warn_only_bullet():
    text = render_report(_manifest(_base_verdict(
        inconclusive_criteria=["ph_band_top_zero"])))
    assert "- 未过的 warn 级判据: `ph_band_top_zero`" in text


def test_coverage_bullets():
    text = render_report(_manifest(
        _base_verdict(),
        criteria_coverage={
            "manual": ["grid_independence"],
            "gate_checked": ["electrodes_disjoint"],
            "not_emitted": ["au_s_bond"],
        },
    ))
    assert "- 需人工评估（无自动发射器）: `grid_independence`" in text
    assert "- 由阶段闸门把关（不产生 check 行）: `electrodes_disjoint`" in text
    assert "- 本次未自动判定（有发射器但未发射）: `au_s_bond`" in text
    assert "全部判据通过" not in text


def test_all_clear_fallback_line():
    text = render_report(_manifest(_base_verdict(
        physics_failures=0)))
    assert "- 全部判据通过（仅代表判据层面未被否证）。" in text


def test_completeness_not_done_rows():
    verdict = _base_verdict(completeness={
        "is_done": False,
        "first_incomplete": "molecule_opt",
        "stages_awaiting": ["aims_scf"],
        "stages_missing": ["molecule_opt"],
    })
    text = render_report(_manifest(verdict))
    assert ("| 完工度 | 未完成：首个未完成阶段 `molecule_opt`；"
            "已采集待验收 aims_scf；缺少 molecule_opt |") in text


def test_error_branch():
    text = render_report(_manifest({"error": "无 TE.dat"}))
    assert "> 判定不可用: 无 TE.dat" in text


def test_no_verdict_branch():
    text = render_report(_manifest({}))
    assert "> 未计算判定" in text
