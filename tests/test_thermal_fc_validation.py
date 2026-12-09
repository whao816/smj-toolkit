"""声子链坏输入：thermal_fc 的力/收敛证据校验，thermal_analyze 的输入自检。

这两处是"已经写了防御代码、但没有测试"的地方：``_check_scf`` 的槽位证据、
``_read_force_data`` 的形状/有限性、``thermal_analyze.prepare`` 的三道
``StageBlocked``。缺测试的风险是——将来有人把某条 raise 改成 warning，
没人会发现。
"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from smj.errors import StageBlocked, StageError
from smj.stages.thermal_analyze import ThermalAnalyzeStage
from smj.stages.thermal_fc import ThermalFcStage

N_ATOMS = 2


# --------------------------------------------------------------------------- #
# thermal_fc._check_scf
# --------------------------------------------------------------------------- #
def _summary(count: int, *, slots=None, **extra) -> dict:
    data = {
        "count": count,
        "slots": slots if slots is not None else
        [{"slot": s, "converged": True} for s in range(count)],
    }
    data.update(extra)
    return data


def test_check_scf_accepts_complete_converged_summary():
    ThermalFcStage._check_scf(_summary(2), 2)


def test_check_scf_rejects_wrong_count():
    with pytest.raises(StageError, match="槽位数或 slots"):
        ThermalFcStage._check_scf(_summary(2), 3)


def test_check_scf_rejects_non_list_slots():
    with pytest.raises(StageError, match="槽位数或 slots"):
        ThermalFcStage._check_scf({"count": 2, "slots": "nope"}, 2)


def test_check_scf_rejects_out_of_range_missing_index():
    with pytest.raises(StageError, match="missing"):
        ThermalFcStage._check_scf(_summary(2, missing=[5]), 2)


def test_check_scf_rejects_duplicate_slot():
    slots = [{"slot": 0, "converged": True}, {"slot": 0, "converged": True}]
    with pytest.raises(StageError, match="重复或无效槽位"):
        ThermalFcStage._check_scf(_summary(2, slots=slots), 2)


def test_check_scf_reports_unconverged_slot_with_retry_hint():
    slots = [{"slot": 0, "converged": True}, {"slot": 1, "converged": False}]
    with pytest.raises(StageError, match=r"--retry 1") as excinfo:
        ThermalFcStage._check_scf(_summary(2, slots=slots), 2)
    assert "SCF 未收敛" in str(excinfo.value)


def test_check_scf_counts_missing_slots_as_retry():
    slots = [{"slot": 0, "converged": True}]
    with pytest.raises(StageError, match=r"--retry 1"):
        ThermalFcStage._check_scf(_summary(2, slots=slots), 2)


# --------------------------------------------------------------------------- #
# thermal_fc._read_force_data
# --------------------------------------------------------------------------- #
def _fc_dir(root: Path, expected: int) -> Path:
    stage_dir = root / "thermal_fc"
    (stage_dir / "fc").mkdir(parents=True, exist_ok=True)
    return stage_dir


def _write_slot(stage_dir: Path, slot: int, forces) -> None:
    path = stage_dir / "fc" / ("%04d" % slot)
    path.mkdir(parents=True, exist_ok=True)
    (path / "forces.json").write_text(
        json.dumps({"forces": forces}), encoding="utf-8")


def _forces(value: float = 0.0):
    return [[value, 0.0, 0.0] for _ in range(N_ATOMS)]


def test_read_force_data_accepts_per_slot_files(workdir):
    stage_dir = _fc_dir(workdir, 2)
    _write_slot(stage_dir, 0, _forces())
    _write_slot(stage_dir, 1, _forces(0.1))
    forces, summary = ThermalFcStage._read_force_data(stage_dir, 2, N_ATOMS)
    assert summary is None
    assert forces.shape == (2, N_ATOMS, 3)
    assert forces[1, 0, 0] == pytest.approx(0.1)


def test_read_force_data_rejects_missing_slots(workdir):
    stage_dir = _fc_dir(workdir, 2)
    _write_slot(stage_dir, 0, _forces())
    with pytest.raises(StageError, match=r"缺 1 个位移点") as excinfo:
        ThermalFcStage._read_force_data(stage_dir, 2, N_ATOMS)
    assert "--retry 1" in str(excinfo.value)


def test_read_force_data_rejects_wrong_shape(workdir):
    stage_dir = _fc_dir(workdir, 1)
    _write_slot(stage_dir, 0, [[0.0, 0.0, 0.0]])
    with pytest.raises(StageError, match="形状或数值无效"):
        ThermalFcStage._read_force_data(stage_dir, 1, N_ATOMS)


def test_read_force_data_rejects_nan(workdir):
    stage_dir = _fc_dir(workdir, 1)
    _write_slot(stage_dir, 0, [[float("nan"), 0.0, 0.0], [0.0, 0.0, 0.0]])
    with pytest.raises(StageError, match="形状或数值无效"):
        ThermalFcStage._read_force_data(stage_dir, 1, N_ATOMS)


def test_read_force_data_rejects_wrong_bundle_length(workdir):
    stage_dir = _fc_dir(workdir, 2)
    (stage_dir / "forces_all.json").write_text(
        json.dumps({"forces": [_forces()]}), encoding="utf-8")
    with pytest.raises(StageError, match="位移点数应为 2"):
        ThermalFcStage._read_force_data(stage_dir, 2, N_ATOMS)


def test_read_force_data_rejects_mismatched_embedded_summary(workdir):
    stage_dir = _fc_dir(workdir, 1)
    (stage_dir / "fc_summary.json").write_text(json.dumps(_summary(1)),
                                               encoding="utf-8")
    (stage_dir / "forces_all.json").write_text(
        json.dumps({"forces": [_forces()],
                    "summary": _summary(1, unknown=[0])}), encoding="utf-8")
    with pytest.raises(StageError, match="收敛证据不符"):
        ThermalFcStage._read_force_data(stage_dir, 1, N_ATOMS)


def test_read_json_rejects_non_object(workdir):
    path = workdir / "list.json"
    path.write_text("[1, 2, 3]", encoding="utf-8")
    with pytest.raises(StageError, match="应为 JSON 对象"):
        ThermalFcStage._read_json(path)


def test_device_indices_empty_when_metadata_missing(workdir):
    ctx = SimpleNamespace(artifact=lambda stage, name: workdir / "nope.json")
    assert ThermalFcStage._device_indices(ctx) == []


# --------------------------------------------------------------------------- #
# thermal_analyze.prepare 的三道 StageBlocked
# --------------------------------------------------------------------------- #
def _analyze_ctx(root: Path, *, lead: Path | None = None) -> SimpleNamespace:
    fc = root / "thermal_fc" / "force_constants.npy"
    fc.parent.mkdir(parents=True, exist_ok=True)
    np.save(fc, np.zeros((2, 2, 2, N_ATOMS, 3)))

    def artifact(stage: str, name: str) -> Path:
        return root / stage / name

    thermal = SimpleNamespace(
        lead_fc=str(lead) if lead is not None else str(root / "lead_fc.npz"),
        fc=SimpleNamespace(cutoff=6.0),
        resolved_temperature=lambda fallback: float(fallback),
    )
    transport = SimpleNamespace(temperature=300.0)
    return SimpleNamespace(
        config=SimpleNamespace(thermal=thermal, transport=transport),
        artifact=artifact,
        resolve=lambda p: Path(p),
        log=lambda *_args: None,
    )


def test_analyze_prepare_blocks_without_force_constants(workdir):
    ctx = _analyze_ctx(workdir)
    (workdir / "thermal_fc" / "force_constants.npy").unlink()
    with pytest.raises(StageBlocked, match="force_constants.npy"):
        ThermalAnalyzeStage().prepare(ctx, workdir / "thermal_analyze")


def test_analyze_prepare_blocks_without_lead_fc(workdir):
    ctx = _analyze_ctx(workdir)
    with pytest.raises(StageBlocked, match="lead_fc"):
        ThermalAnalyzeStage().prepare(ctx, workdir / "thermal_analyze")


def test_analyze_prepare_wraps_lead_selfcheck_failure(workdir, monkeypatch):
    lead = workdir / "lead_fc.npz"
    lead.write_bytes(b"not really a lead fc")
    ctx = _analyze_ctx(workdir, lead=lead)

    def boom(_path):
        raise ValueError("bad lead fc")

    monkeypatch.setattr("smj.stages.thermal_analyze.load_lead_fc", boom)
    (workdir / "thermal_device").mkdir(parents=True, exist_ok=True)
    (workdir / "thermal_device" / "device_metadata.json").write_text(
        "{}", encoding="utf-8")
    (workdir / "thermal_fc" / "geometry.in").write_text(
        "  atom 0 0 0 Au\n", encoding="utf-8")
    with pytest.raises(StageBlocked, match="自检失败"):
        ThermalAnalyzeStage().prepare(ctx, workdir / "thermal_analyze")
