"""C10：评估层级（numerical / physical / external）。

钉子：三层分开报、只有 assessed/not_assessed、每层带 reason；
``not_assessed`` 绝不因为"没发现问题"就变成 assessed。
"""

from __future__ import annotations

import json

from smj import confidence as conf
from smj.report import render_report


def _budget(run, u_combined=0.012, terms=None):
    (run / "junction_analyze").mkdir(parents=True, exist_ok=True)
    payload = {"schema": "smj.uncertainty.v1",
               "type_a": {"u_combined": u_combined,
                          "terms": terms or [{"name": "fermi_alignment",
                                              "status": "assessed", "u": u_combined}]},
               "type_b": {"terms": []}}
    (run / "junction_analyze" / "uncertainty.json").write_text(
        json.dumps(payload), encoding="utf-8")


def test_all_levels_not_assessed_on_empty_run(workdir):
    payload = conf.confidence(workdir)
    assert payload["assessed"] == []
    for level in conf.LEVELS:
        assert payload["levels"][level]["status"] == conf.NOT_ASSESSED
        assert payload["levels"][level]["reason"]


def test_numerical_needs_a_budget(workdir):
    _budget(workdir)
    payload = conf.confidence(workdir)
    assert payload["levels"]["numerical"]["status"] == conf.ASSESSED
    assert payload["levels"]["numerical"]["assessed_terms"] == ["fermi_alignment"]


def test_budget_without_a_class_terms_is_not_assessed(workdir):
    _budget(workdir, u_combined=None)
    payload = conf.confidence(workdir)
    assert payload["levels"]["numerical"]["status"] == conf.NOT_ASSESSED


def test_physical_needs_applicable_gates(workdir):
    verdict = {"physics_verdict": "inconclusive",
               "checks": [{"name": "g_in_theory_band", "physical": True,
                           "applicable": True},
                          {"name": "aims_scf", "physical": False}]}
    payload = conf.confidence(workdir, verdict=verdict)
    assert payload["levels"]["physical"]["status"] == conf.ASSESSED
    assert payload["levels"]["physical"]["gates"] == ["g_in_theory_band"]


def test_physical_absent_gates_stays_not_assessed(workdir):
    verdict = {"physics_verdict": "inconclusive", "reason": "没有可适用的物理闸门",
               "checks": [{"name": "aims_scf", "physical": False}]}
    payload = conf.confidence(workdir, verdict=verdict)
    assert payload["levels"]["physical"]["status"] == conf.NOT_ASSESSED
    assert payload["levels"]["physical"]["reason"] == "没有可适用的物理闸门"


def test_external_needs_reproduction_artifact(workdir):
    (workdir / "reproduction.json").write_text(json.dumps({"status": "assessed",
                                                          "source": "other-group"}), encoding="utf-8")
    assert conf.confidence(workdir)["levels"]["external"]["status"] == conf.ASSESSED


def test_render_line_lists_three_levels():
    payload = {"levels": {"numerical": {"status": "assessed"},
                          "physical": {"status": "assessed"},
                          "external": {"status": "not_assessed"}}}
    assert conf.render_line(payload) == "numerical assessed · physical assessed · external not_assessed"


def test_report_prints_levels_row():
    manifest = {"verdict": {"physics_verdict": "inconclusive", "wording": "无法判定",
                            "allowed_action": "停", "errors": 0, "warnings": 0},
                "state": {"statuses": {}}, "totals": {},
                "confidence": {"levels": {"numerical": {"status": "assessed"},
                                          "physical": {"status": "assessed"},
                                          "external": {"status": "not_assessed"}}}}
    text = render_report(manifest)
    assert "| 评估层级 | numerical assessed · physical assessed · external not_assessed |" in text
