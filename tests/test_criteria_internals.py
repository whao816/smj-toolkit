"""criteria.py 内部小分支（2026-12-09 变异存活体：L112/L421/L592/L789）。"""
from __future__ import annotations

import json

import pytest

from smj.junction import criteria as C


def test_all_registry_entries_are_implemented():
    assert all(c["implemented"] is True for c in C.CRITERIA)


def test_lint_registry_reads_doi_and_locator_keys():
    ok = [{"name": "x", "kind": "physical", "implemented": True,
           "emitter": "validate", "source": {"doi": "10.1/x", "locator": "摘要"}}]
    assert C.lint_registry(ok) == []

    missing = [{"name": "x", "kind": "physical", "implemented": True,
                "emitter": "validate", "source": {"locator": "摘要"}}]
    problems = C.lint_registry(missing)
    assert len(problems) == 1
    assert "缺 source" in problems[0]["issue"]


@pytest.mark.parametrize("spec,app,family,open_shell,expected", [
    ({"applies_to": {"families": ("Au-BDT-Au",)}}, True, None, False,
     "[适用域: 适用; 体系族 未知]"),
    ({"applies_to": {"families": ("Au-BDT-Au",)}}, False, None, False,
     "[适用域: 不适用(体系族未知, 无标定依据, 仅记录); 体系族 未知]"),
    ({"applies_to": {"families": ("Au-BDT-Au",)}}, False, "Au-2CN-Au", False,
     "[适用域: 不适用(该族未标定, 仅记录); 体系族 Au-2CN-Au]"),
    ({"applies_to": {"families": ("Au-BDT-Au",)}}, False, None, True,
     "[适用域: 不适用(开壳层未校准, 仅记录); 体系族 未知]"),
    ({"name": "no-domain"}, False, None, False, ""),
])
def test_applicability_tail_wording(spec, app, family, open_shell, expected):
    assert C._applicability_tail(spec, app, family, open_shell=open_shell) == expected


def _wide_te(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# non-spin-polarized calculation"]
    for i in range(-5, 6):
        lines.append("%.3f %.3f 0.5" % (i * 0.1, i * 1.0))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_spin_results_found_under_junction_analyze_dir(workdir):
    base = workdir / "run"
    te_dir = base / "aitranss_te"
    _wide_te(te_dir / "TE.dat")
    jdir = base / "junction_analyze"
    jdir.mkdir(parents=True, exist_ok=True)
    (jdir / "results.json").write_text(json.dumps({"spin": {
        "channels": 2,
        "g_over_g0_total": 0.5,
        "L0_alpha": 0.5,
        "L0_beta": 0.5,
        "S_alpha_uV_per_K": 1.0,
        "S_beta_uV_per_K": 1.0,
        "S_total_uV_per_K": 1.0,
    }}), encoding="utf-8")

    checks = C.evaluate_run_criteria(te_dir, multiplicity=3)
    spin = [c for c in checks if c["name"] == "spin_channel_consistency"]
    assert len(spin) == 1
    assert spin[0]["applicable"] is True
    assert spin[0]["passed"] is True


def test_spin_results_missing_falls_back_to_not_applicable(workdir):
    te_dir = workdir / "run"
    _wide_te(te_dir / "TE.dat")
    checks = C.evaluate_run_criteria(te_dir, multiplicity=3)
    spin = [c for c in checks if c["name"] == "spin_channel_consistency"][0]
    assert spin["applicable"] is False
