"""蜕变关系（C7）：关系本身的评测逻辑，用合成夹具，不碰真实 run。

真实关系登记在 ``metamorphic/dataset.yaml``（只登记已有产物）；这里证明
"关系写对了没有"——不变关系能抓出改动，链式关系能抓出不衰减，冻结关系能
抓出"该失败却通过"。
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from smj import metamorphic

EF_HARTREE = -0.1795


def _spectrum(n: int = 201, center: float = 0.30, width: float = 0.15,
              baseline: float = 0.05) -> list[tuple[float, float, float]]:
    rows = []
    for i in range(n):
        e = -1.0 + 2.0 * i / (n - 1)
        t = 0.6 * math.exp(-((e - center) / width) ** 2) + baseline
        rows.append((EF_HARTREE + e, e, t))
    return rows


def _write_te(run_dir: Path, rows) -> Path:
    stage = run_dir / "aitranss_te"
    stage.mkdir(parents=True, exist_ok=True)
    lines = ["# bias = 0.000000 V efermi = %.12f H" % EF_HARTREE]
    lines += ["%.10f %.10f %.10e" % row for row in rows]
    te = stage / "TE.dat"
    te.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return te


def _write_kconv(path: Path, base: str, refined: str, relative_change: float) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({
        "schema": "smj.siesta-kconv.v1",
        "base": {"name": base},
        "refined": {"name": refined},
        "metrics": {"G_over_G0": {"relative_change": relative_change}},
    }), encoding="utf-8")
    return path


# --------------------------------------------------------------------------- #
# 不变关系
# --------------------------------------------------------------------------- #
def test_invariance_passes_for_identical_spectra(workdir):
    _write_te(workdir / "a", _spectrum())
    _write_te(workdir / "b", _spectrum())
    spec = {"id": "x", "kind": "invariance", "claim": "c",
            "tolerance_relative": 0.02}
    item = metamorphic._eval_invariance(spec, {"a": "a", "b": "b"}, workdir, 300.0)
    assert item["status"] == "passed"
    assert abs(item["evidence"]["relative_change"]) < 1e-9


def test_invariance_violated_by_real_change(workdir):
    _write_te(workdir / "a", _spectrum(baseline=0.05))
    _write_te(workdir / "b", _spectrum(baseline=0.05 * 1.3))
    spec = {"id": "x", "kind": "invariance", "claim": "c",
            "tolerance_relative": 0.02}
    item = metamorphic._eval_invariance(spec, {"a": "a", "b": "b"}, workdir, 300.0)
    assert item["status"] == "violated"
    assert item["evidence"]["relative_change"] > 0.2


def test_known_violation_flags_unexpected_pass(workdir):
    _write_te(workdir / "a", _spectrum())
    _write_te(workdir / "b", _spectrum())
    spec = {"id": "cluster_size_invariance", "kind": "known_violation",
            "claim": "c", "tolerance_relative": 0.05}
    item = metamorphic._eval_invariance(spec, {"a": "a", "b": "b"}, workdir, 300.0)
    assert item["status"] == "unexpectedly_passed"
    assert "该更新登记表" in item["detail"]


def test_known_violation_stays_frozen(workdir):
    _write_te(workdir / "a", _spectrum(baseline=0.05))
    _write_te(workdir / "b", _spectrum(baseline=0.05 * 1.3))
    spec = {"id": "cluster_size_invariance", "kind": "known_violation",
            "claim": "c", "tolerance_relative": 0.05}
    item = metamorphic._eval_invariance(spec, {"a": "a", "b": "b"}, workdir, 300.0)
    assert item["status"] == "known_violation"


# --------------------------------------------------------------------------- #
# 链式关系
# --------------------------------------------------------------------------- #
def _chain_spec() -> dict:
    return {"id": "chain", "kind": "bounded_change", "claim": "c",
            "min_step_relative": 0.01}


def test_chain_decay_passes(workdir):
    _write_kconv(workdir / "k1.json", "flat", "k5", 0.2285)
    _write_kconv(workdir / "k2.json", "k5", "k5tb7", 0.0565)
    item = metamorphic._eval_chain(
        _chain_spec(), {"chain": ["k1.json", "k2.json"]}, workdir)
    assert item["status"] == "passed"
    assert item["evidence"]["decaying"] is True


def test_chain_violated_when_not_decaying(workdir):
    _write_kconv(workdir / "k1.json", "flat", "k5", 0.05)
    _write_kconv(workdir / "k2.json", "k5", "k5tb7", 0.20)
    item = metamorphic._eval_chain(
        _chain_spec(), {"chain": ["k1.json", "k2.json"]}, workdir)
    assert item["status"] == "violated"
    assert "未衰减" in item["detail"]


def test_chain_violated_when_step_below_floor(workdir):
    _write_kconv(workdir / "k1.json", "flat", "k5", 0.004)
    _write_kconv(workdir / "k2.json", "k5", "k5tb7", 0.001)
    item = metamorphic._eval_chain(
        _chain_spec(), {"chain": ["k1.json", "k2.json"]}, workdir)
    assert item["status"] == "violated"
    assert "没真正改变结果" in item["detail"]


def test_chain_discontinuity_is_refused(workdir):
    _write_kconv(workdir / "k1.json", "flat", "k5", 0.2285)
    _write_kconv(workdir / "k2.json", "other", "k5tb7", 0.0565)
    # 不连续必须在评测时说出来（evaluate 会把它翻成 not_assessed），
    # 不能静默当成"没关系"。
    with pytest.raises(metamorphic.SmjError) as excinfo:
        metamorphic._eval_chain(
            _chain_spec(), {"chain": ["k1.json", "k2.json"]}, workdir)
    assert "链不连续" in str(excinfo.value)


# --------------------------------------------------------------------------- #
# 汇总与渲染
# --------------------------------------------------------------------------- #
def test_evaluate_marks_missing_entries(workdir):
    payload = metamorphic.evaluate({}, root=workdir)
    assert payload["schema"] == "smj.metamorphic.v1"
    statuses = {item["id"]: item["status"] for item in payload["relations"]}
    assert set(statuses.values()) == {"not_assessed"}
    assert payload["ok"] is True


def test_evaluate_and_render_real_registry(workdir):
    _write_kconv(workdir / "k1.json", "flat", "k5", 0.2285)
    _write_kconv(workdir / "k2.json", "k5", "k5tb7", 0.0565)
    payload = metamorphic.evaluate(
        {"k_mesh_steps_decay": {"chain": ["k1.json", "k2.json"]}}, root=workdir)
    assert payload["relations"][1]["status"] == "passed"
    text = metamorphic.render(payload)
    assert "k_mesh_steps_decay" in text and "**passed**" in text


def test_frozen_set_is_documented():
    """known_violation 必须真在登记表里，避免名字改了 ratchet 静默失效。"""
    frozen = {spec["id"] for spec in metamorphic.RELATIONS
              if spec["kind"] == "known_violation"}
    assert frozen == set(metamorphic.KNOWN_VIOLATIONS)


# --------------------------------------------------------------------------- #
# C8：接进 smj verify
# --------------------------------------------------------------------------- #
def _dataset_for(workdir: Path, a: str, b: str) -> Path:
    import yaml

    path = workdir / "dataset.yaml"
    path.write_text(yaml.safe_dump(
        {"relations": {"tip_direction_invariance": {"a": a, "b": b}}},
        allow_unicode=True), encoding="utf-8")
    return path


def test_cli_verify_metamorphic_passes(workdir):
    from smj.cli import main

    _write_te(workdir / "a", _spectrum())
    _write_te(workdir / "b", _spectrum())
    dataset = _dataset_for(workdir, str(workdir / "a"), str(workdir / "b"))
    assert main(["verify", "--metamorphic", "--dataset", str(dataset)]) == 0


def test_cli_verify_metamorphic_violation_fails(workdir):
    from smj.cli import main

    _write_te(workdir / "a", _spectrum(baseline=0.05))
    _write_te(workdir / "b", _spectrum(baseline=0.08))
    dataset = _dataset_for(workdir, str(workdir / "a"), str(workdir / "b"))
    assert main(["verify", "--metamorphic", "--dataset", str(dataset)]) == 1
