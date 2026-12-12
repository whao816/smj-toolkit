"""契约测试：外部脚本、报告与用户配置依赖的稳定接口。

这些不是实现细节——子命令名、阶段序、状态名、退出码、``results.json`` 的键、
判据注册表都被 ``docs/reference.md``（机器生成）与下游脚本引用。改动其中任何
一项必须同步重跑 ``python scripts/gen_docs.py``；CI 的 docs job 会拦住忘记的
改动。
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pytest

from smj import cli, state
from smj.junction import landauer
from smj.junction.criteria import (
    CRITERIA,
    EMITTERS,
    EXPECTED_RESONANCE,
    KNOWN_GAPS,
    PHYSICAL_NAMES,
    lint_registry,
    manual_criteria,
)
from smj.stages import all_stages
from smj.verdict import JUDGMENT_SCHEMA, judgment_fingerprint, judgment_sources

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "demo"

#: 顶层子命令：``smj <命令>``。新增/删除即 breaking——请同时更新
#: ``docs/smj-计算流程梳理.md`` 与 ``docs/reference.md``。
EXPECTED_COMMANDS = {
    "analyze",
    "audit",
    "budget",
    "benchmark",
    "conformers",
    "contacts",
    "electrode-compare",
    "ensemble",
    "init",
    "lead-fc",
    "pdos",
    "plan",
    "plot",
    "preflight",
    "report",
    "review",
    "run",
    "siesta-kconv",
    "species",
    "spin",
    "stage",
    "status",
    "thermal",
    "thermal-compare",
    "variants",
    "verify",
}


def _subparsers(parser: argparse.ArgumentParser) -> dict[str, argparse.ArgumentParser]:
    action = next(
        (a for a in parser._actions if isinstance(a, argparse._SubParsersAction)),
        None,
    )
    assert action is not None, "parser 没有子命令"
    return dict(action.choices)


def _option_strings(parser: argparse.ArgumentParser) -> set[str]:
    out: set[str] = set()
    for action in parser._actions:
        out.update(action.option_strings)
    return out


def test_top_level_commands_locked():
    assert set(_subparsers(cli.build_parser())) == EXPECTED_COMMANDS


def test_contacts_has_plan_and_compare():
    contacts = _subparsers(cli.build_parser())["contacts"]
    assert set(_subparsers(contacts)) == {"plan", "compare"}


def test_analyze_and_audit_take_no_positional_run():
    """``smj analyze`` 从配置的 run_dir 取数（0.4 起的口径），不接受 ``smj analyze <run>``。"""
    parser = cli.build_parser()
    commands = _subparsers(parser)
    for name in ("analyze", "audit", "report"):
        positionals = [
            a
            for a in commands[name]._actions
            if not a.option_strings and a.dest != "help"
        ]
        assert positionals == [], (name, [a.dest for a in positionals])


def test_stage_sequences_locked():
    assert state.STAGE_ORDER == (
        "molecule_opt",
        "aims_tip_relax",
        "electrode_build",
        "aims_scf",
        "aitranss_te",
        "junction_analyze",
    )
    assert state.SIESTA_STAGE_ORDER == (
        "molecule_opt",
        "siesta_electrode",
        "siesta_junction_relax",
        "transiesta_scf",
        "tbtrans_te",
        "junction_analyze",
    )
    assert state.THERMAL_STAGE_ORDER == (
        "thermal_device",
        "thermal_relax",
        "thermal_fc",
        "thermal_analyze",
    )
    assert state.OPTIONAL_STAGES == {"molecule_dscf": "molecule_opt"}
    assert state.LEGACY_STAGES == ("au_relax",)
    assert state.REMOTE_STAGES == (
        "molecule_opt",
        "aims_tip_relax",
        "aims_scf",
        "aitranss_te",
    )
    assert state.LOCAL_STAGES == ("electrode_build", "junction_analyze")


def test_statuses_and_exit_codes_locked():
    assert state.STATUSES == (
        "pending",
        "prepared",
        "submitted",
        "submit_unknown",
        "waiting",
        "finished",
        "failed",
        "collected",
        "skipped",
    )
    assert state.DONE_STATUSES == ("finished", "collected", "skipped")
    assert (cli.EXIT_OK, cli.EXIT_FAILED, cli.EXIT_UNFINISHED) == (0, 1, 2)


def test_stage_aliases_resolve():
    assert state.normalize_stage("g16") == "molecule_opt"
    assert state.normalize_stage("te") == "aitranss_te"
    assert state.normalize_stage("tfc") == "thermal_fc"
    with pytest.raises(Exception):
        state.normalize_stage("no-such-stage")


def test_registered_stages_are_instances_with_outputs():
    stages = all_stages()
    names = [stage.name for stage in stages]
    order = set(state.STAGE_ORDER)
    assert [n for n in names if n in order] == list(state.STAGE_ORDER)
    thermal = set(state.THERMAL_STAGE_ORDER)
    assert [n for n in names if n in thermal] == list(state.THERMAL_STAGE_ORDER)
    assert "au_relax" in names
    for stage in stages:
        assert isinstance(stage.outputs, tuple) and stage.outputs
        assert isinstance(stage.needs_submit, bool)
        assert stage.depends == tuple(stage.depends)


def test_criteria_registry_shape():
    assert len(CRITERIA) == 24
    names = [c["name"] for c in CRITERIA]
    assert len(names) == len(set(names))
    physical = [c for c in CRITERIA if c["kind"] == "physical"]
    assert len(physical) == 14
    for criterion in CRITERIA:
        for key in ("name", "kind", "gate", "implemented", "note", "emitter"):
            assert key in criterion, (criterion.get("name"), key)
        assert criterion["kind"] in ("physical", "engineering")
        assert criterion["gate"] in ("error", "warn")
        assert criterion["emitter"] in EMITTERS, criterion["name"]
        source = criterion.get("source")
        if source is not None:
            assert "doi" in source and "locator" in source, criterion["name"]


def test_every_criterion_has_an_emitter():
    """24 条判据都必须声明运行时归属（m02283 ②）。

    没有发射器的判据只能标 ``manual``；lint_registry 会拦下缺 emitter 的新条目。
    """
    issues = [x for x in lint_registry() if "emitter" in x.get("issue", "")]
    assert issues == []
    assert manual_criteria() == ("grid_independence",)
    counts = {kind: sum(1 for c in CRITERIA if c["emitter"] == kind) for kind in EMITTERS}
    assert counts["run_criteria"] == 9
    assert counts["validate"] == 13
    assert counts["stage_collect"] == 1
    assert counts["manual"] == 1
    assert sum(counts.values()) == 24


def test_known_gaps_are_registered_and_ratchet_shrinks_only():
    assert KNOWN_GAPS <= set(PHYSICAL_NAMES)
    # 已知缺口只许关掉，不许新增；这条测试就是"新增必须先解释"的闸门。
    assert KNOWN_GAPS == {
        "k_e_zt_order",
        "te_fermi_quadrature",
        "te_thermal_window_coverage",
    }


def test_physical_criteria_have_sources_or_are_known_gaps():
    """物理判据必须有文献源；只有已登记的数值约定可以暂时例外。"""
    allow = set(KNOWN_GAPS) | {"te_window_covers_efermi"}
    missing = [
        c["name"]
        for c in CRITERIA
        if c["kind"] == "physical" and c["implemented"] and not c.get("source")
        and c["name"] not in allow
    ]
    assert missing == []


def test_expected_resonance_families_locked():
    assert set(EXPECTED_RESONANCE) == {
        "Au-BDT-Au",
        "Au-(4,4'-bipyridine)-Au",
        "Au-(2,6-azulenedithiol)-Au",
        "Au-alkane-dithiol-Au",
        "Au-(1,4-diaminobenzene)-Au",
    }
    for family, spec in EXPECTED_RESONANCE.items():
        # 烷烃链没有分子内共振峰，channel 为 None 是设计而非缺省
        assert spec["channel"] in (None, "HOMO", "LUMO"), family


def test_analyze_te_result_keys():
    """``results.json`` 的输运块键名是下游脚本与报告的接口。"""
    te_files = sorted(DEMO.glob("**/aitranss_te/TE.dat")) if DEMO.is_dir() else []
    if not te_files:
        pytest.skip("仓库里没有 demo TE.dat")
    result = landauer.analyze_te(te_files[0])
    assert set(result) == {
        "source",
        "temperature_K",
        "points",
        "L0",
        "L1",
        "L2",
        "log10_G_over_G0_like",
        "S_uV_per_K",
        "k_e_pW_per_K",
        "ZT_electronic",
        "fermi_nearest",
        "thermal_window",
        "fermi_quadrature",
        "max_transmission",
        "input_energy_order",
        "reordered",
        "negative_transmission_points",
        "warnings",
    }
    assert result["points"] > 0
    assert result["temperature_K"] == pytest.approx(300.0)
    assert set(result["thermal_window"]) >= {"kbt_ev", "coverage", "e_min_ev", "e_max_ev"}
    assert set(result["fermi_quadrature"]) >= {"ratio", "first_moment_kbt"}


def test_judgment_fingerprint_is_stable_and_hex():
    first = judgment_fingerprint()
    assert first == judgment_fingerprint()  # lru_cache 语义
    assert len(first) == 64 and all(ch in "0123456789abcdef" for ch in first)
    assert JUDGMENT_SCHEMA == "smj.judgment.v3"


def test_judgment_sources_cover_verdict_modules():
    """判据实现不止 criteria/validate：landauer/checks/siesta 报告也会改结论（m02283 ①）。"""
    rel = {path.as_posix().split("src/smj/", 1)[-1]
           for path in judgment_sources()}
    for required in (
        "verdict.py",
        "checks.py",
        "siesta/report.py",
        "junction/criteria.py",
        "junction/validate.py",
        "junction/landauer.py",
    ):
        assert required in rel, required
