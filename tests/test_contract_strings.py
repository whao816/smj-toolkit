"""判定数据结构与文案的契约（变异测试存活体的另一半）。

2026-12-09 变异测试：``verdict.py`` 18 个变异体存活 5 个，全部落在字典键名、
状态名与 detail 文案上——断言"函数被调用了"抓不到这些问题，只有把键集合与
前缀文本钉住才行。
"""
from __future__ import annotations

import pytest

from smj.junction import criteria as C
from smj.verdict import apply_completeness, stage_acceptance


def _verdict(**overrides):
    base = {
        "checks": [],
        "passed": True,
        "engineering_passed": True,
        "errors": 0,
        "warnings": 0,
        "physics_verdict": "inconclusive",
        "failed_criteria": [],
        "inconclusive_criteria": [],
        "missing_evidence_criteria": [],
    }
    base.update(overrides)
    return base


def test_apply_completeness_output_keys_are_stable():
    out = apply_completeness(_verdict(), is_done=True, first_incomplete=None,
                             missing=[])
    assert set(out) == {
        "checks", "passed", "engineering_passed", "errors", "warnings",
        "physics_verdict", "failed_criteria", "inconclusive_criteria",
        "missing_evidence_criteria", "engineering_errors", "physics_failures",
        "completeness",
    }
    assert set(out["completeness"]) == {
        "is_done", "first_incomplete", "stages_missing", "stages_awaiting"}


def test_run_incomplete_check_shape_and_detail():
    out = apply_completeness(_verdict(), is_done=False,
                             first_incomplete="molecule_opt",
                             missing=["molecule_opt"], awaiting=["aims_scf"])
    check = out["checks"][-1]
    assert set(check) >= {"name", "kind", "severity", "passed", "detail"}
    assert check["name"] == "run_incomplete"
    assert check["kind"] == "engineering"
    assert check["severity"] == "error"
    assert check["passed"] is False
    assert check["detail"] == (
        "run 未走完；首个未完成阶段 molecule_opt；"
        "已采集待验收 aims_scf；缺少阶段 molecule_opt")


def test_completeness_is_idempotent():
    first = apply_completeness(_verdict(), is_done=False,
                               first_incomplete="molecule_opt",
                               missing=["molecule_opt"])
    second = apply_completeness(first, is_done=False,
                                first_incomplete="molecule_opt",
                                missing=["molecule_opt"])
    assert second["failed_criteria"].count("run_incomplete") == 1
    assert second["errors"] == 1
    assert [c["name"] for c in second["checks"]].count("run_incomplete") == 1


def test_done_run_records_a_passing_run_incomplete_check():
    out = apply_completeness(_verdict(), is_done=True, first_incomplete=None,
                             missing=[])
    assert [c["name"] for c in out["checks"]] == ["run_incomplete"]
    assert out["checks"][0]["passed"] is True
    assert out["checks"][0]["detail"] == "全部阶段已验收"
    assert "run_incomplete" not in out["failed_criteria"]
    assert out["passed"] is True


def test_stage_acceptance_status_classes():
    awaiting, missing = stage_acceptance(
        {"molecule_opt": "collected", "aims_scf": "finished",
         "aitranss_te": "pending", "junction_analyze": "skipped"},
        ["molecule_opt", "aims_scf", "aitranss_te", "junction_analyze"])
    assert awaiting == ["aims_scf"]
    assert missing == ["aitranss_te"]


def test_physics_verdict_passed_and_failed_wording():
    passed = C.physics_verdict([
        {"name": "g_in_theory_band", "kind": "physical",
         "severity": "error", "passed": True, "applicable": True},
    ])
    assert passed["physics_verdict"] == "passed"
    assert passed["wording"] == "支持 H0"
    assert passed["allowed_action"] == "可进入发布(A5)/预测卡(A4)"

    failed = C.physics_verdict([
        {"name": "te_window_covers_efermi", "kind": "physical",
         "severity": "error", "passed": False, "applicable": True},
    ])
    assert failed["physics_verdict"] == "failed"
    assert failed["wording"] == "否证 H0"
    assert failed["failed_criteria"] == ["te_window_covers_efermi"]
    assert "不得进入预测模式" in failed["allowed_action"]


def test_physics_verdict_empty_checks_is_no_checks_not_pass():
    out = C.physics_verdict([])
    assert out["physics_verdict"] == "inconclusive"
    assert out["wording"] == "无法判定"
    assert out["inconclusive_criteria"] == ["no_checks"]


def test_physics_verdict_missing_and_not_applicable_are_separate():
    missing = C.physics_verdict([
        {"name": "te_present", "kind": "physical", "severity": "error",
         "passed": False, "applicable": True, "missing": True},
    ])
    assert missing["missing_evidence_criteria"] == ["te_present"]
    assert missing["inconclusive_criteria"] == []

    not_applicable = C.physics_verdict([
        {"name": "g_in_theory_band", "kind": "physical", "severity": "error",
         "passed": False, "applicable": False},
    ])
    assert not_applicable["not_applicable_criteria"] == ["g_in_theory_band"]
    assert not_applicable["inconclusive_criteria"] == ["no_applicable_gate"]


def test_physics_verdict_unregistered_check_never_refutes():
    out = C.physics_verdict([
        {"name": "legacy_check", "kind": "physical", "severity": "error",
         "passed": False, "applicable": True},
    ])
    assert out["physics_verdict"] == "inconclusive"
    assert out["unregistered_checks"] == ["legacy_check"]
    assert out["failed_criteria"] == []


def test_gated_family_criterion_does_not_refute_without_family():
    """带 applies_to 的判据（g_in_theory_band）缺族信息时只记录，不作闸门。"""
    out = C.physics_verdict([
        {"name": "g_in_theory_band", "kind": "physical", "severity": "error",
         "passed": False, "applicable": True},
    ])
    assert out["physics_verdict"] == "inconclusive"
    assert "g_in_theory_band" not in out["failed_criteria"]


def test_emitted_check_dicts_have_the_documented_keys(workdir):
    te = workdir / "TE.dat"
    lines = ["#non-spin-polarized calculation",
             "#bias = 0.000000 V    efermi = 0.000000000000 H",
             "#   E [Hartree]       E-EF [eV]       T(E) per spin"]
    for e in range(-500, 501):
        lines.append("  0.0000000000  %+.8f  %.10E" % (e / 100.0, 0.5))
    te.write_text("\n".join(lines) + "\n", encoding="utf-8")

    checks = C.evaluate_run_criteria(workdir)
    assert {c["name"] for c in checks} >= {
        "te_window_covers_efermi", "te_thermal_window_coverage",
        "te_fermi_quadrature", "t_ef_resonance_attribution",
    }
    for check in checks:
        assert set(check) >= {"name", "value", "passed", "severity", "detail",
                              "applicable"}
        assert check["severity"] in {"error", "warn", "info"}
        assert isinstance(check["detail"], str) and check["detail"]


def test_te_present_missing_and_unparseable_prefixes(workdir):
    missing = C.evaluate_run_criteria(workdir)
    assert len(missing) == 1
    assert missing[0]["name"] == "te_present"
    assert missing[0]["missing"] is True
    assert missing[0]["detail"].startswith("缺 TE.dat: 物理判据无法评估")

    (workdir / "TE.dat").write_text("not a table\n", encoding="utf-8")
    broken = C.evaluate_run_criteria(workdir)
    assert broken[0]["missing"] is True
    assert broken[0]["detail"].startswith("TE.dat 存在但解析失败")


# ---- verdict.py 内部小分支（变异存活体 L82/L111/L161/L168） ---------------

def test_judgment_fingerprint_cache_is_single_entry():
    from smj.verdict import judgment_fingerprint
    assert judgment_fingerprint.cache_info().maxsize == 1


def test_is_physical_prefers_kind_field():
    from smj.verdict import _is_physical
    assert _is_physical({"kind": "physical", "name": "not_registered"}) is True
    assert _is_physical({"kind": "engineering", "name": "g_in_theory_band"}) is False
    assert _is_physical({"name": "g_in_theory_band"}) is True
    assert _is_physical({"name": "unknown_check"}) is False


def test_apply_completeness_always_appends_synthetic_check():
    out = apply_completeness(
        {"checks": [], "passed": True, "errors": 0, "warnings": 0,
         "failed_criteria": []},
        is_done=True, first_incomplete=None, missing=[])
    names = [c["name"] for c in out["checks"]]
    assert names == ["run_incomplete"]
    assert out["checks"][0]["passed"] is True


def test_apply_completeness_splits_engineering_and_physics_failures():
    verdict = {
        "checks": [
            {"name": "g_in_theory_band", "kind": "physical", "severity": "error",
             "passed": False, "detail": "x"},
            {"name": "aims_scf", "kind": "engineering", "severity": "error",
             "passed": False, "detail": "y"},
            {"name": "te_present", "kind": "engineering", "severity": "error",
             "passed": False, "detail": "z"},
        ],
        "failed_criteria": ["g_in_theory_band", "aims_scf", "te_present"],
    }
    out = apply_completeness(verdict, is_done=True, first_incomplete=None, missing=[])
    assert out["engineering_errors"] == 2
    assert out["physics_failures"] == 1
    assert out["errors"] == 3
