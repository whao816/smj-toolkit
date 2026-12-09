"""声子（热导）链的解析/校验边界。

覆盖两个此前零覆盖的阶段，且只断言"输入残缺时是否 fail-closed"：

* ``thermal_device`` — 本地阶段，metadata 由自己写出、随后又被自己读回；
  metadata 缺字段/类型不对时必须给 ``StageError``，不能漏成 ``KeyError``。
* ``thermal_relax`` — 远端阶段，``aims.out`` 的三种残缺：截断（无正常结束行）、
  未收敛、没有力块，以及缺 ``geometry.in.next_step``。

这两类残缺在真实集群上都会遇到（作业超时被杀、步数耗尽、control.in 漏
``compute_forces``），而后果都是"力常数来自错误构型"，所以必须硬失败。
"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from smj.errors import StageBlocked, StageError
from smj.stages.thermal_device import ThermalDeviceStage
from smj.stages.thermal_relax import ThermalRelaxStage

GEOMETRY = """\
  atom  0.00000000  0.00000000  0.00000000 H
  atom  0.74000000  0.00000000  0.00000000 H
  atom  0.00000000  0.74000000  0.00000000 H
"""

AIMS_OUT = """\
FHI-aims version      : 221103
aims_uuid             : TEST-UUID
Commit number         : TEST-COMMIT

  Self-consistency cycle converged.
  Relaxation step number     1: Predicting new coordinates.
  Self-consistency cycle converged.

  Total atomic forces (unitary forces cleaned) [eV/Ang]:
  |    1           -0.100000000000000E+00          0.200000000000000E+00          0.000000000000000E+00
  |    2            0.100000000000000E+00         -0.200000000000000E+00          0.000000000000000E+00
  |    3            0.300000000000000E+00          0.000000000000000E+00          0.000000000000000E+00

  Net remaining forces (excluding translations, rotations) in present geometry:
  Maximum force component is  0.300000E+00 eV/A.
  Present geometry is converged.

Have a nice day.
"""


def _ctx(root: Path, *, threshold: float = 1.0e-2) -> SimpleNamespace:
    run_dir = root / "run"

    def require_stage_file(stage: str, name: str, **_kwargs) -> Path:
        path = run_dir / stage / name
        if not path.exists():
            raise StageBlocked(stage, "缺少 %s/%s" % (stage, name))
        return path

    thermal = SimpleNamespace(
        fc=SimpleNamespace(relax_force_threshold=threshold))
    return SimpleNamespace(
        config=SimpleNamespace(thermal=thermal),
        run_dir=run_dir,
        require_stage_file=require_stage_file,
        log=lambda *_args: None,
        resolve=lambda p: Path(p),
        override_path=lambda _key: None,
    )


def _write(root: Path, rel: str, text: str) -> Path:
    path = root / "run" / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


# --------------------------------------------------------------------------- #
# thermal_device.collect
# --------------------------------------------------------------------------- #
def _device_metadata(**overrides) -> dict:
    meta = {
        "n_atoms": 3,
        "device_indices": [1, 2],
        "lead_indices": [3],
        "molecule_indices": [1],
        "removed_h": [2],
        "spec": {"in_plane": [2, 3], "electrode_layers": 2},
        "lattice": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 20.0]],
    }
    meta.update(overrides)
    return meta


def test_device_collect_records_counts_and_displacements(workdir):
    _write(workdir, "thermal_device/geometry.in", GEOMETRY)
    _write(workdir, "thermal_device/device_metadata.json",
           json.dumps(_device_metadata()))
    stage = ThermalDeviceStage()
    collected = stage.collect(_ctx(workdir), workdir / "run" / "thermal_device")
    results = collected.results["thermal_device"]
    assert results["n_atoms"] == 3
    assert results["molecule_atoms"] == 1
    assert results["removed_h"] == [2]
    assert results["atoms_per_layer"] == 6
    assert results["layers_per_side"] == 2
    assert results["n_device_atoms"] == 2
    assert results["n_lead_atoms"] == 1
    assert results["n_displacements"] == 12


def test_device_collect_missing_geometry_is_blocked(workdir):
    _write(workdir, "thermal_device/device_metadata.json",
           json.dumps(_device_metadata()))
    with pytest.raises(StageBlocked):
        ThermalDeviceStage().collect(
            _ctx(workdir), workdir / "run" / "thermal_device")


def test_device_collect_bad_json_is_stage_error(workdir):
    _write(workdir, "thermal_device/geometry.in", GEOMETRY)
    _write(workdir, "thermal_device/device_metadata.json", "{ not json")
    with pytest.raises(StageError, match="无法解析 device_metadata.json"):
        ThermalDeviceStage().collect(
            _ctx(workdir), workdir / "run" / "thermal_device")


def test_device_collect_atom_count_mismatch(workdir):
    _write(workdir, "thermal_device/geometry.in", GEOMETRY)
    _write(workdir, "thermal_device/device_metadata.json",
           json.dumps(_device_metadata(n_atoms=5)))
    with pytest.raises(StageError, match="原子数不一致"):
        ThermalDeviceStage().collect(
            _ctx(workdir), workdir / "run" / "thermal_device")


def test_device_collect_partition_mismatch(workdir):
    _write(workdir, "thermal_device/geometry.in", GEOMETRY)
    _write(workdir, "thermal_device/device_metadata.json",
           json.dumps(_device_metadata(lead_indices=[])))
    with pytest.raises(StageError, match="分区不完整"):
        ThermalDeviceStage().collect(
            _ctx(workdir), workdir / "run" / "thermal_device")


def test_device_collect_missing_spec_is_stage_error(workdir):
    """spec 缺失时不能漏成 KeyError —— 报告要能解释为什么 collect 失败。"""
    _write(workdir, "thermal_device/geometry.in", GEOMETRY)
    meta = _device_metadata()
    meta.pop("spec")
    _write(workdir, "thermal_device/device_metadata.json", json.dumps(meta))
    with pytest.raises(StageError, match="device_metadata.json 缺少"):
        ThermalDeviceStage().collect(
            _ctx(workdir), workdir / "run" / "thermal_device")


# --------------------------------------------------------------------------- #
# thermal_relax.collect
# --------------------------------------------------------------------------- #
def _relax_dir(root: Path, *, log: str | None = None,
               next_step: bool = True) -> Path:
    stage_dir = root / "run" / "thermal_relax"
    stage_dir.mkdir(parents=True, exist_ok=True)
    (stage_dir / "aims.out").write_text(
        AIMS_OUT if log is None else log, encoding="utf-8")
    if next_step:
        (stage_dir / "geometry.in.next_step").write_text(
            GEOMETRY, encoding="utf-8")
    return stage_dir


def test_relax_collect_records_max_force_and_blocks(workdir):
    stage_dir = _relax_dir(workdir)
    collected = ThermalRelaxStage().collect(_ctx(workdir), stage_dir)
    results = collected.results["thermal_relax"]
    assert results["atom_count"] == 3
    assert results["relax_converged"] is True
    assert results["n_force_blocks"] == 1
    assert results["max_force_ev_per_A"] == pytest.approx(0.3)
    assert results["force_threshold_ev_per_A"] == pytest.approx(1.0e-2)


def test_relax_collect_truncated_log_is_rejected(workdir):
    truncated = AIMS_OUT.replace("Have a nice day.", "")
    stage_dir = _relax_dir(workdir, log=truncated)
    with pytest.raises(StageError, match="未正常结束"):
        ThermalRelaxStage().collect(_ctx(workdir), stage_dir)


def test_relax_collect_not_converged_is_rejected(workdir):
    not_converged = AIMS_OUT.replace(
        "Present geometry is converged.",
        "Present geometry is not yet converged.")
    stage_dir = _relax_dir(workdir, log=not_converged)
    with pytest.raises(StageError, match="未收敛"):
        ThermalRelaxStage().collect(_ctx(workdir), stage_dir)


def test_relax_collect_without_force_block_is_rejected(workdir):
    lines = [ln for ln in AIMS_OUT.splitlines()
             if "Total atomic forces" not in ln and not ln.strip().startswith("|")]
    stage_dir = _relax_dir(workdir, log="\n".join(lines) + "\n")
    with pytest.raises(StageError, match="解析力块失败"):
        ThermalRelaxStage().collect(_ctx(workdir), stage_dir)


def test_relax_collect_without_next_step_is_rejected(workdir):
    stage_dir = _relax_dir(workdir, next_step=False)
    with pytest.raises(StageError, match="缺 geometry.in.next_step"):
        ThermalRelaxStage().collect(_ctx(workdir), stage_dir)


def test_relax_collect_records_known_aims_version(workdir):
    stage_dir = _relax_dir(workdir)
    collected = ThermalRelaxStage().collect(_ctx(workdir), stage_dir)
    results = collected.results["thermal_relax"]
    assert results["aims_version"] == "221103"
    assert not any("白名单" in note for note in collected.notes)


def test_relax_collect_warns_on_unverified_aims_version(workdir):
    stage_dir = _relax_dir(workdir, log=AIMS_OUT.replace("221103", "240507"))
    collected = ThermalRelaxStage().collect(_ctx(workdir), stage_dir)
    assert collected.results["thermal_relax"]["aims_version"] == "240507"
    assert any("未在已验证白名单" in note for note in collected.notes)


def test_relax_collect_warns_when_version_is_missing(workdir):
    log = AIMS_OUT.replace("FHI-aims version      : 221103\n", "")
    stage_dir = _relax_dir(workdir, log=log)
    collected = ThermalRelaxStage().collect(_ctx(workdir), stage_dir)
    assert collected.results["thermal_relax"]["aims_version"] is None
    assert any("未解析到 FHI-aims 版本" in note for note in collected.notes)
