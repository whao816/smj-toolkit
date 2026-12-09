"""报告 0.1 判定节的六类分支（变异测试后补的分支回归）。

背景：``report.py`` 的 0.1 节把 manifest 里的判定机器地翻成 Markdown。
"全部判据通过"与"有判据没跑过"在读者眼里很容易混为一谈；这些分支各自
对应一种必须显式说出来的状态，所以逐条钉住文案与触发条件。

2026-12-09 变异测试：该段有多个存活变异体（兜底条件、None 回退、文案）。
"""
from __future__ import annotations

from smj.report import render_report


def _manifest(overrides=None, coverage=None):
    verdict = {
        "passed": True,
        "engineering_passed": True,
        "engineering_errors": 0,
        "physics_failures": 0,
        "errors": 0,
        "warnings": 0,
        "physics_verdict": "passed",
        "wording": "未否证 H0",
        "allowed_action": "可继续",
        "failed_criteria": [],
        "inconclusive_criteria": [],
        "missing_evidence_criteria": [],
        "unregistered_checks": [],
        "completeness": {
            "is_done": True,
            "first_incomplete": None,
            "stages_missing": [],
            "stages_awaiting": [],
        },
    }
    verdict.update(overrides or {})
    man = {
        "schema": "smj.report.v1",
        "run_id": "t",
        "root": "C:/run/t",
        "generated_at": "2026-12-09T00:00:00+08:00",
        "state": {"stages": {}, "first_incomplete": None},
        "inputs": {"mode": "slurm-ssh"},
        "totals": {"stages": 7, "gib": 0.1},
        "resources": {},
        "transport": {},
        "failures": [],
        "warnings": [],
        "verdict": verdict,
    }
    if coverage is not None:
        man["criteria_coverage"] = coverage
    return man


def test_failed_error_criteria_are_listed_as_h0_refutation():
    text = render_report(_manifest({
        "passed": False, "physics_verdict": "failed", "wording": "否证 H0",
        "failed_criteria": ["g_in_theory_band"], "physics_failures": 1,
    }))
    assert "- 否证 H0 的 error 级判据: `g_in_theory_band`" in text
    assert "| 物理判定 | 否证 H0（failed） |" in text


def test_missing_evidence_is_separated_from_refutation():
    text = render_report(_manifest({
        "physics_verdict": "inconclusive",
        "missing_evidence_criteria": ["te_present"],
    }))
    assert "- 证据缺失（无法判定, 非否证）: `te_present`" in text
    assert "- 否证 H0 的 error 级判据" not in text


def test_no_applicable_gate_is_not_read_as_pass():
    text = render_report(_manifest({
        "physics_verdict": "inconclusive",
        "inconclusive_criteria": ["no_applicable_gate"],
    }))
    assert "- 无适用族闸门（`no_applicable_gate`）" in text
    assert "不能据此判定通过" in text
    assert "全部判据通过" not in text


def test_warn_only_criteria_are_reported_separately():
    text = render_report(_manifest({
        "physics_verdict": "inconclusive",
        "inconclusive_criteria": ["k_e_zt_order"],
    }))
    assert "- 未过的 warn 级判据: `k_e_zt_order`" in text


def test_unregistered_checks_are_not_silently_dropped():
    text = render_report(_manifest({
        "physics_verdict": "inconclusive",
        "unregistered_checks": ["legacy_check"],
    }))
    assert "- 未登记判据（未参与 H0 归约）: `legacy_check`" in text


def test_coverage_reports_manual_gate_checked_and_not_emitted():
    text = render_report(_manifest(coverage={
        "manual": ["grid_independence"],
        "gate_checked": ["electrodes_disjoint"],
        "not_emitted": ["scf_converged"],
    }))
    assert "- 需人工评估（无自动发射器）: `grid_independence`" in text
    assert "- 由阶段闸门把关（不产生 check 行）: `electrodes_disjoint`" in text
    assert "- 本次未自动判定（有发射器但未发射）: `scf_converged`" in text


def test_full_pass_line_requires_no_pending_coverage():
    clean = render_report(_manifest())
    assert "- 全部判据通过（仅代表判据层面未被否证）。" in clean

    pending = render_report(_manifest(coverage={"not_emitted": ["te_present"]}))
    assert "全部判据通过" not in pending


def test_engineering_failure_row_and_split_counts():
    text = render_report(_manifest({
        "passed": False,
        "engineering_passed": False,
        "engineering_errors": 2,
        "physics_failures": 1,
        "warnings": 3,
    }))
    assert "| 工程判定 | 未通过（工程错误=2） |" in text
    assert "| 判据分账 | 工程错误 2 / 物理失败 1 / 警告 3 |" in text


def test_engineering_rows_fall_back_to_legacy_keys():
    """旧 manifest 没有 engineering_* 键：退回 passed/errors，不能显示 None。"""
    # 旧 manifest 只有 passed/errors；engineering_* 为 None 时必须回退。
    text = render_report(_manifest({
        "passed": False,
        "errors": 4,
        "engineering_passed": None,
        "engineering_errors": None,
    }))
    assert "| 工程判定 | 未通过（工程错误=4） |" in text


def test_incomplete_run_reports_awaiting_and_missing_stages():
    text = render_report(_manifest({
        "passed": False,
        "engineering_passed": False,
        "engineering_errors": 1,
        "completeness": {
            "is_done": False,
            "first_incomplete": "aims_scf",
            "stages_awaiting": ["aims_scf"],
            "stages_missing": ["aitranss_te"],
        },
    }))
    assert "| 完工度 | 未完成：首个未完成阶段 `aims_scf`；" in text
    assert "已采集待验收 aims_scf" in text
    assert "缺少 aitranss_te" in text


def test_verdict_error_and_absent_verdict_are_explicit():
    man = _manifest()
    man["verdict"] = {"error": "manifest 判定段损坏"}
    broken = render_report(man)
    assert "> 判定不可用: manifest 判定段损坏" in broken

    man = _manifest()
    man.pop("verdict")
    absent = render_report(man)
    assert "> 未计算判定（`--no-checks`" in absent
