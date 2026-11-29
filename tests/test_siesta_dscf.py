"""ΔSCF 可选阶段 ``molecule_dscf``：解析、配置规则、链路开关、准备与收集。

全部使用仓库内 ``workdir`` 夹具（``tmp_path`` 在 DSH 沙箱下会被拒绝）。
SIESTA 侧的日志/``.XV`` 都是按真实 5.4.2 文本形状伪造的，不提交任何作业。
"""

from types import SimpleNamespace

import numpy as np
import pytest

from smj.errors import ConfigError, StageError


# --------------------------------------------------------------------------- #
# 夹具
# --------------------------------------------------------------------------- #
WATER = (
    "3\nwater\n"
    "O 0.000000 0.000000 0.117000\n"
    "H 0.000000 0.757000 -0.468000\n"
    "H 0.000000 -0.757000 -0.468000\n"
)


def _config(root, **dscf):
    from smj.config import ClusterConfig
    return SimpleNamespace(
        molecule=SimpleNamespace(charge=0, multiplicity=1),
        transport=SimpleNamespace(backend="transiesta"),
        cluster=ClusterConfig(),
        siesta={
            "basis": {"O": "DZP", "H": "DZP"},
            "pseudopotentials": {"O": "O.psf", "H": "H.psf"},
            "dscf": {"enabled": True, **dscf},
            "electrode": {"in_plane": [3, 3]},
        },
    )


def _run(root, *, collected=True, **dscf):
    """在 ``root`` 下造一个已收集的 molecule_opt 上游。"""
    from smj.siesta.io import dump, sha

    config = _config(root, **dscf)
    for element in ("O", "H"):
        (root / f"{element}.psf").write_text(element + "\n", encoding="ascii")
    mol = root / "molecule_opt"
    mol.mkdir(parents=True)
    xyz = mol / "opt.xyz"
    xyz.write_text(WATER, encoding="ascii")
    cell = (np.eye(3) * 20.0).tolist()
    geometry = {"elements": ["O", "H", "H"], "positions": [[0.0, 0.0, 0.117],
                                                           [0.0, 0.757, -0.468],
                                                           [0.0, -0.757, -0.468]],
                "cell": cell}
    dump(mol / "geometry.json", geometry)
    if collected:
        dump(mol / "molecule.json", {"stage": "molecule_opt", "files": {"opt.xyz": sha(xyz)}})
    ctx = SimpleNamespace(config=config, resolve=lambda p: root / p if p else None,
                          stage_dir=lambda name: root / name)
    return ctx, geometry


def _log(energy_eV, *, madelung_eV=None, iterations=7, extra="", marker_only=False):
    lines = ["Version         : 5.4.2",
             f"scf:   {iterations}  0  0  0  0 {energy_eV:.6f} 0"]
    if extra:
        lines.append(extra)
    lines += [f"siesta: E_KS(eV) = {energy_eV:.6f}",
              f"SCF cycle converged after {iterations} iterations"]
    if madelung_eV is not None:
        lines.append("madelung: Charged system with SC cell, correction = "
                     f"{madelung_eV:.6f} eV")
    elif marker_only:
        # 真实 SIESTA 5.4.2 的形态：只有标记，没有数值。
        lines.append("madelung: Charged system with SC cell")
    lines.append(">> End of run:   10-JAN-2025")
    return "\n".join(lines) + "\n"


def _xv(geometry, *, shift=None, cell=None):
    """按 relaxed_geometry 的期望格式写 XV 文本（Bohr、按元素排序的物种编号）。"""
    from smj.checks import ATOMIC_NUMBERS
    from smj.siesta.io import BOHR

    elements = geometry["elements"]
    labels = sorted(set(elements))
    cell_A = np.asarray(cell if cell is not None else geometry["cell"], dtype=float)
    positions = np.asarray(geometry["positions"], dtype=float)
    if shift is not None:
        positions = positions + np.asarray(shift, dtype=float)
    rows = [" ".join(f"{v / BOHR:.10f}" for v in row) for row in cell_A]
    rows.append(str(len(elements)))
    for element, position in zip(elements, positions):
        sid = labels.index(element) + 1
        rows.append(f"{sid} {ATOMIC_NUMBERS[element]} "
                    + " ".join(f"{v / BOHR:.10f}" for v in position) + " 0 0 0")
    return "\n".join(rows) + "\n"


def _simulate(ctx, root, geometry, *, neutral=-450.0, cation=-449.1, anion=-450.5,
              madelung=(0.1, 0.2), drift=None, drop_marker=None):
    """prepare 之后伪造三个单点的日志与 XV，并写 output.sha256。"""
    from smj.siesta.dscf import STAGES
    from smj.siesta.io import sha

    stage = STAGES["molecule_dscf"]
    d = root / stage.name
    energies = {"neutral": neutral, "cation": cation, "anion": anion}
    for index, name in enumerate(("neutral", "cation", "anion")):
        value = None if name == "neutral" else madelung[index - 1]
        if drop_marker == name:
            value = None
            text = _log(energies[name], madelung_eV=None)
        else:
            text = _log(energies[name], madelung_eV=value)
        if drop_marker == name:
            text = text.replace("madelung: Charged system with SC cell", "madelung: skipped")
        (d / f"{name}.out").write_text(text, encoding="ascii")
        shift = drift if (drift is not None and name == "cation") else None
        (d / f"{name}.XV").write_text(_xv(geometry, shift=shift), encoding="ascii")
    (d / "output.sha256").write_text(
        "".join(f"{sha(d / p)}  {p}\n" for p in ["input.sha256", *stage.raw]),
        encoding="ascii")
    return stage, d


# --------------------------------------------------------------------------- #
# 日志解析
# --------------------------------------------------------------------------- #
def test_parse_total_energy_prefers_last_eks_value():
    from smj.siesta.dscf import parse_total_energy
    log = ("siesta: E_KS(eV) = -450.000000\n"
           "siesta: Etot    = -33.0000 Ry\n"
           "Total = -450.0000 eV\n"
           "siesta: E_KS(eV) = -449.500000\n")
    parsed = parse_total_energy(log)
    assert parsed["format"] == "E_KS"
    assert parsed["energy_eV"] == pytest.approx(-449.5)
    assert parsed["raw_unit"] == "eV"


def test_parse_total_energy_converts_rydberg():
    from smj.siesta.dscf import RY_EV, parse_total_energy
    parsed = parse_total_energy("siesta: Etot    = -33.0 Ry\n")
    assert parsed["format"] == "Etot_Ry" and parsed["raw_unit"] == "Ry"
    assert parsed["energy_eV"] == pytest.approx(-33.0 * RY_EV)


def test_parse_total_energy_falls_back_to_total_ev():
    from smj.siesta.dscf import parse_total_energy
    parsed = parse_total_energy("Total = -1.2345 eV\n")
    assert parsed["format"] == "Total_eV"
    assert parsed["energy_eV"] == pytest.approx(-1.2345)


def test_parse_total_energy_error_quotes_log_tail():
    from smj.siesta.dscf import parse_total_energy
    with pytest.raises(StageError, match="无法解析总能"):
        parse_total_energy("line one\nline two\n")


def test_parse_madelung_takes_last_value_with_units():
    from smj.siesta.dscf import RY_EV, parse_madelung
    log = ("madelung: Charged system with SC cell\n"
           "madelung: correction 0.05 Ry\n"
           "madelung: correction 0.100 eV\n")
    assert parse_madelung(log) == pytest.approx(0.100)
    assert parse_madelung("madelung: only 0.05 Ry\n") == pytest.approx(0.05 * RY_EV)
    assert parse_madelung("madelung: Charged system with SC cell\n") is None


# --------------------------------------------------------------------------- #
# 配置规则
# --------------------------------------------------------------------------- #
def test_validate_dscf_settings_rejects_bad_shapes():
    from smj.siesta.dscf import validate_dscf_settings
    validate_dscf_settings({"enabled": True, "cation_multiplicity": None})
    with pytest.raises(ConfigError, match="映射"):
        validate_dscf_settings(["enabled"])
    with pytest.raises(ConfigError, match="未知"):
        validate_dscf_settings({"enabled": True, "cation_mult": 2})
    with pytest.raises(ConfigError, match="true/false"):
        validate_dscf_settings({"enabled": "yes"})
    with pytest.raises(ConfigError, match="正整数"):
        validate_dscf_settings({"enabled": True, "anion_multiplicity": 0})
    with pytest.raises(ConfigError, match="正整数"):
        validate_dscf_settings({"enabled": True, "anion_multiplicity": 1.5})


def test_resolve_states_defaults_doublets_for_closed_shell(workdir):
    from smj.siesta.dscf import resolve_states
    (workdir / "opt.xyz").write_text(WATER, encoding="ascii")
    states = resolve_states(_config(workdir), workdir / "opt.xyz")
    assert states == {"neutral": {"charge": 0, "multiplicity": 1},
                      "cation": {"charge": 1, "multiplicity": 2},
                      "anion": {"charge": -1, "multiplicity": 2}}


def test_resolve_states_refuses_to_guess_open_shell_ions(workdir):
    from smj.siesta.dscf import resolve_states
    (workdir / "opt.xyz").write_text(WATER, encoding="ascii")
    config = _config(workdir)
    config.molecule.multiplicity = 3
    with pytest.raises(ConfigError, match="必须显式给出"):
        resolve_states(config, workdir / "opt.xyz")
    config.siesta["dscf"].update(cation_multiplicity=4, anion_multiplicity=2)
    assert resolve_states(config, workdir / "opt.xyz")["cation"]["multiplicity"] == 4


def test_resolve_states_checks_electron_parity(workdir):
    from smj.siesta.dscf import resolve_states
    (workdir / "opt.xyz").write_text(WATER, encoding="ascii")
    config = _config(workdir, cation_multiplicity=3)
    with pytest.raises(ConfigError, match="矛盾"):
        resolve_states(config, workdir / "opt.xyz")


def test_resolve_states_requires_neutral_charge(workdir):
    from smj.siesta.dscf import resolve_states
    (workdir / "opt.xyz").write_text(WATER, encoding="ascii")
    config = _config(workdir)
    config.molecule.charge = 1
    with pytest.raises(ConfigError, match="charge: 0"):
        resolve_states(config, workdir / "opt.xyz")


# --------------------------------------------------------------------------- #
# 链路开关
# --------------------------------------------------------------------------- #
def test_optional_stage_only_lists_when_enabled(workdir):
    from smj.state import electronic_stages, optional_stages, stage_range
    config = _config(workdir)
    assert optional_stages(config) == ("molecule_dscf",)
    assert electronic_stages("transiesta", optional_stages(config))[1] == "molecule_dscf"
    assert stage_range("molecule_opt", "siesta_electrode", backend="transiesta",
                       optional=optional_stages(config)) == [
        "molecule_opt", "molecule_dscf", "siesta_electrode"]
    config.siesta["dscf"]["enabled"] = False
    assert optional_stages(config) == ()
    assert "molecule_dscf" not in electronic_stages("transiesta")
    other = _config(workdir)
    other.transport.backend = "aitranss"
    assert optional_stages(other) == ()


def test_run_state_syncs_optional_stage_and_keeps_history(workdir):
    from smj.state import RunState
    state = RunState.load(workdir / "state.json", run="demo", backend="transiesta")
    assert "molecule_dscf" not in state.order
    state.sync_optional(("molecule_dscf",))
    assert state.order[1] == "molecule_dscf"
    assert state.extra["stages"]["molecule_dscf"] is True
    assert state.stage("molecule_dscf").status in ("pending", "blocked")
    state.sync_optional(())
    assert "molecule_dscf" not in state.order
    assert "stages" not in state.extra


def test_run_state_round_trip_keeps_optional_stage(workdir):
    """可选阶段开关必须随 state.json 落盘，否则重新加载后 order 丢掉它。"""
    from smj.state import RunState
    state = RunState.load(workdir / "state.json", run="demo", backend="transiesta")
    state.sync_optional(("molecule_dscf",))
    state.save()
    loaded = RunState.load(workdir / "state.json", run="demo", backend="transiesta")
    assert loaded.order[1] == "molecule_dscf"
    assert loaded.extra["stages"]["molecule_dscf"] is True


def test_normalize_stage_accepts_optional_stage():
    from smj.state import normalize_stage
    assert normalize_stage("molecule_dscf") == "molecule_dscf"


# --------------------------------------------------------------------------- #
# prepare / collect
# --------------------------------------------------------------------------- #
def test_dscf_prepare_writes_three_single_points(workdir):
    from smj.siesta.dscf import STAGES
    ctx, _ = _run(workdir)
    d = workdir / "molecule_dscf"
    prepared = STAGES["molecule_dscf"].prepare(ctx, d)
    assert prepared.script == "sub_siesta.sh"
    names = {p.name for p in prepared.inputs}
    assert {"neutral.fdf", "cation.fdf", "anion.fdf", "geometry.json", "input.sha256"} <= names
    neutral = (d / "neutral.fdf").read_text()
    cation = (d / "cation.fdf").read_text()
    anion = (d / "anion.fdf").read_text()
    assert "MD.Steps 0" in neutral and "NetCharge 0" in neutral
    assert "NetCharge 1" in cation and "NetCharge -1" in anion
    assert "Spin.Fix true" in cation and "Spin.Total 1" in cation
    assert "SystemLabel neutral" in neutral and "SystemLabel anion" in anion
    script = (d / "sub_siesta.sh").read_text()
    assert script.count("siesta neutral.fdf") == 1
    assert "siesta cation.fdf" in script and "siesta anion.fdf" in script


def test_dscf_collect_computes_ip_ea_and_corrected_values(workdir):
    from smj.siesta.dscf import STAGES
    ctx, geometry = _run(workdir)
    stage = STAGES["molecule_dscf"]
    stage.prepare(ctx, workdir / stage.name)
    _simulate(ctx, workdir, geometry)
    result = stage.collect(ctx, workdir / stage.name).results
    assert result["schema"] == "smj.siesta-dscf.v1"
    assert result["ip_raw_eV"] == pytest.approx(0.9)
    assert result["ea_raw_eV"] == pytest.approx(0.5)
    assert result["u_raw_eV"] == pytest.approx(0.4)
    # corrected = E − madelung；阳离子 −449.1−0.1、阴离子 −450.5−0.2
    assert result["ip_eV"] == pytest.approx(0.8)
    assert result["ea_eV"] == pytest.approx(0.7)
    assert result["u_eV"] == pytest.approx(0.1)
    assert result["madelung_sign_unverified"] is True
    assert result["states"]["cation"]["scf_iterations"] == 7
    assert "气相垂直" in result["scope"]
    d = workdir / stage.name
    assert (d / "dscf.json").is_file()


def test_dscf_collect_rejects_geometry_drift(workdir):
    from smj.siesta.dscf import STAGES
    ctx, geometry = _run(workdir)
    stage = STAGES["molecule_dscf"]
    stage.prepare(ctx, workdir / stage.name)
    _simulate(ctx, workdir, geometry, drift=(0.0, 0.0, 1e-3))
    with pytest.raises(StageError, match="移动"):
        stage.collect(ctx, workdir / stage.name)


def test_dscf_collect_requires_madelung_marker_for_charged_states(workdir):
    from smj.siesta.dscf import STAGES
    ctx, geometry = _run(workdir)
    stage = STAGES["molecule_dscf"]
    stage.prepare(ctx, workdir / stage.name)
    _simulate(ctx, workdir, geometry, drop_marker="cation")
    with pytest.raises(StageError, match="Madelung"):
        stage.collect(ctx, workdir / stage.name)


def test_dscf_collect_keeps_raw_when_log_has_marker_only(workdir):
    """真实 5.4.2 的 ``madelung:`` 行没有数值：corrected 置空、raw 保留。"""
    from smj.siesta.dscf import STAGES
    from smj.siesta.io import sha

    ctx, geometry = _run(workdir)
    stage = STAGES["molecule_dscf"]
    d = workdir / stage.name
    stage.prepare(ctx, d)
    _simulate(ctx, workdir, geometry)
    for name, energy in (("cation", -449.1), ("anion", -450.5)):
        (d / f"{name}.out").write_text(_log(energy, marker_only=True), encoding="ascii")
    (d / "output.sha256").write_text(
        "".join(f"{sha(d / p)}  {p}\n" for p in ["input.sha256", *stage.raw]),
        encoding="ascii")
    result = stage.collect(ctx, d).results
    assert result["ip_eV"] is None and result["ea_eV"] is None and result["u_eV"] is None
    assert result["ip_raw_eV"] == pytest.approx(0.9)
    assert result["ea_raw_eV"] == pytest.approx(0.5)
    assert result["madelung_value_missing"] is True
    assert result["madelung_sign_unverified"] is False
