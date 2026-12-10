"""C2：报告 §0.3 不确定度两栏（2026-12-09）。

验收：A 类合成值与 B 类单边带**分两栏**出现，报告里绝不出现"合并后的单一
误差棒"；预算缺失时显式写"未做"，而不是静默省略（省略会被读成 0）。
"""

from __future__ import annotations

import json
from pathlib import Path

from smj.report import _uncertainty_summary, render_report


def _payload() -> dict:
    return {
        "schema": "smj.uncertainty.v1",
        "baseline": {"log10_G_over_G0": -2.8778, "G_over_G0": 0.0013249},
        "type_a": {
            "u_combined": 0.0124,
            "terms": [
                {"name": "fermi_alignment", "class": "A", "status": "assessed",
                 "method": "sensitivity_transfer", "u": 0.0123},
                {"name": "k_points", "class": "A", "status": "not_assessed",
                 "reason": "没有 k 点收敛数据"},
            ],
            "rule": "u_A = sqrt(Σ u_i²)",
        },
        "type_b": {
            "terms": [
                {"name": "basis_set", "class": "B", "status": "assessed",
                 "method": "method_variation",
                 "band": {"low": -0.0039, "high": 0.0118}},
            ],
            "rule": "单边带逐项列出",
        },
        "protocol": {"baseline": "a" * 64,
                     "variants": [{"protocol_sha256": "c" * 64}],
                     "consistent": False},
        "warnings": ["变体与基线协议不同"],
    }


def _write_run(root: Path, payload: dict | str) -> Path:
    target = root / "junction_analyze"
    target.mkdir(parents=True)
    text = payload if isinstance(payload, str) else json.dumps(payload)
    (target / "uncertainty.json").write_text(text, encoding="utf-8")
    return root


def test_summary_none_when_absent(workdir):
    assert _uncertainty_summary(workdir) is None


def test_summary_error_when_unparsable(workdir):
    _write_run(workdir, "{not json")
    summary = _uncertainty_summary(workdir)
    assert summary is not None and "不可解析" in summary["error"]


def test_summary_keeps_two_columns(workdir):
    _write_run(workdir, _payload())
    summary = _uncertainty_summary(workdir)
    assert summary["type_a"]["u_combined"] == 0.0124
    assert [t["name"] for t in summary["type_a"]["terms"]] == [
        "fermi_alignment", "k_points"]
    assert summary["type_b"]["terms"][0]["band"]["high"] == 0.0118


def test_report_section_has_both_columns(workdir):
    _write_run(workdir, _payload())
    manifest = {"run_id": "t", "uncertainty": _uncertainty_summary(workdir)}
    text = render_report(manifest)
    assert "## 0.3 不确定度" in text
    assert "### A 类（可 RSS）" in text
    assert "### B 类（单边带，只并列）" in text
    # A 的合成值只出现一次，且等于输入；B 的单边带没有被并进去。
    assert text.count("**合成 u_A**") == 1
    assert "1.24e-02" in text
    assert "1.18e-02" in text
    assert "两栏不合并" in text


def test_report_flags_not_assessed_and_protocol(workdir):
    _write_run(workdir, _payload())
    text = render_report({"run_id": "t",
                          "uncertainty": _uncertainty_summary(workdir)})
    assert "`k_points`" in text and "not_assessed" in text
    assert "缺项意味着 u_A 是**下限**" in text
    assert "协议不一致" in text


def test_report_declares_missing_budget(workdir):
    text = render_report({"run_id": "t", "uncertainty": None})
    assert "## 0.3 不确定度" in text
    assert "未做预算" in text
    assert "不等于「不确定度为 0」" in text
