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


def _log(energy_eV, *, emadel_eV=None, iterations=7, extra="", marker=True):
    lines = ["Version         : 5.4.2",
             f"scf:   {iterations}  0  0  0  0 {energy_eV:.6f} 0"]
    if extra:
        lines.append(extra)
    lines += [f"siesta: E_KS(eV) = {energy_eV:.6f}",
              f"SCF cycle converged after {iterations} iterations"]
    if marker:
        lines.append("madelung: Charged system with SC cell")
    if emadel_eV is not None:
        # 5.4.2 的真实形态：能量分解里打印 siesta: Emadel（eV），已加进 Etot。
        lines += [f"siesta: Emadel  =         {emadel_eV:.6f}",
                  f"siesta: Etot    =      {energy_eV:.6f}"]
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
              emadel=(0.1, 0.2), drift=None, drop_marker=None, drop_emadel=False):
    """prepare 之后伪造三个单点的日志与 XV，并写 output.sha256。

    日志里的总能按 5.4.2 的口径**已含** Emadel；``emadel`` 是阳/阴离子的
    ``siesta: Emadel`` 值（eV）。
    """
    from smj.siesta.dscf import STAGES
    from smj.siesta.io import sha

    stage = STAGES["molecule_dscf"]
    d = root / stage.name
    energies = {"neutral": neutral, "cation": cation, "anion": anion}
    for index, name in enumerate(("neutral", "cation", "anion")):
        value = None if name == "neutral" else emadel[index - 1]
        if name != "neutral" and drop_emadel:
            value = None
        marker = not (drop_marker == name)
        text = _log(energies[name], emadel_eV=value, marker=marker)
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


def test_parse_emadel_takes_last_block_in_electronvolts():
    """``siesta: Emadel`` 是 eV，且能量分解会打印两次，取最后一次。"""
    from smj.siesta.dscf import parse_emadel
    log = ("siesta: Emadel  =         0.900000\n"
           "siesta: Etot    =      -916.000000\n"
           "siesta: Emadel  =         0.925392\n"
           "siesta: Etot    =      -916.964824\n")
    assert parse_emadel(log) == pytest.approx(0.925392)
    assert parse_emadel("madelung: Charged system with SC cell\n") is None


def test_cell_shape_and_warning_detection():
    from smj.siesta.dscf import cell_shape
    assert cell_shape("madelung: Charged system with SC cell\n") == "sc"
    assert cell_shape("madelung: Charged system with BCC cell\n") == "bcc"
    assert cell_shape("nothing here\n") is None


def test_analytic_madelung_matches_siesta_formula():
    """独立复算必须与 SIESTA ``Emad = q²·5.6745947/(2L)``（Ry）一致。"""
    from smj.siesta.dscf import BOHR_A, RY_EV, SC_ALPHA, analytic_madelung_eV
    cell = np.eye(3) * 22.075
    expected = SC_ALPHA / (2.0 * 22.075 / BOHR_A) * RY_EV
    assert analytic_madelung_eV(1, cell) == pytest.approx(expected)
    assert analytic_madelung_eV(-1, cell) == pytest.approx(expected)
    assert analytic_madelung_eV(1, np.eye(3)) == pytest.approx(
        SC_ALPHA / (2.0 * 1.0 / BOHR_A) * RY_EV)
    # 非立方胞不猜：SIESTA 也不会套用这个修正
    skewed = np.eye(3) * 20.0
    skewed[2, 2] = 30.0
    assert analytic_madelung_eV(1, skewed) is None


def test_parse_emadel_yaml_reads_ry(workdir):
    """OUTVARS.yml 的 ``Emadel`` 是 Ry；换算成 eV。"""
    from smj.siesta.dscf import RY_EV, parse_emadel_yaml
    path = workdir / "cation.OUTVARS.yml"
    path.write_text("energies:\n  Emadel:           0.68015089E-01\n", encoding="ascii")
    assert parse_emadel_yaml(path) == pytest.approx(0.068015089 * RY_EV)
    assert parse_emadel_yaml(workdir / "missing.yml") is None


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


def test_dscf_collect_computes_ip_ea_from_corrected_totals(workdir):
    """日志里的 Etot 已含 Makov–Payne 领头项：IP/EA 直接相减，不再二次减 Emadel。"""
    from smj.siesta.dscf import STAGES
    ctx, geometry = _run(workdir)
    stage = STAGES["molecule_dscf"]
    stage.prepare(ctx, workdir / stage.name)
    _simulate(ctx, workdir, geometry)
    result = stage.collect(ctx, workdir / stage.name).results
    assert result["schema"] == "smj.siesta-dscf.v2"
    assert result["ip_eV"] == pytest.approx(0.9)
    assert result["ea_eV"] == pytest.approx(0.5)
    assert result["u_eV"] == pytest.approx(0.4)
    assert result["madelung_applied"] is True
    # 未修正口径 = 总能减去 SIESTA 已加的 Emadel：−449.2 与 −450.7
    assert result["ip_uncorrected_eV"] == pytest.approx(0.8)
    assert result["ea_uncorrected_eV"] == pytest.approx(0.7)
    assert result["u_uncorrected_eV"] == pytest.approx(0.1)
    assert result["states"]["cation"]["madelung_eV"] == pytest.approx(0.1)
    assert result["states"]["cation"]["madelung_source"] == "log"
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


def test_dscf_collect_falls_back_to_outvars_yaml(workdir):
    """日志缺 ``siesta: Emadel`` 时读被搬出来的 OUTVARS.yml（Ry → eV）。"""
    from smj.siesta.dscf import RY_EV, STAGES
    ctx, geometry = _run(workdir)
    stage = STAGES["molecule_dscf"]
    d = workdir / stage.name
    stage.prepare(ctx, d)
    _simulate(ctx, workdir, geometry, drop_emadel=True)
    (d / "cation.OUTVARS.yml").write_text(
        "energies:\n  Emadel:           0.00734639\n", encoding="ascii")
    (d / "anion.OUTVARS.yml").write_text(
        "energies:\n  Emadel:           0.01469278\n", encoding="ascii")
    result = stage.collect(ctx, d).results
    assert result["states"]["cation"]["madelung_source"] == "outvars"
    assert result["states"]["cation"]["madelung_eV"] == pytest.approx(0.00734639 * RY_EV)
    assert result["madelung_applied"] is True


def test_dscf_collect_falls_back_to_analytic_madelung(workdir):
    """日志与 OUTVARS 都没有数值时，用立方超胞解析式复算并给出 warning。"""
    from smj.siesta.dscf import SC_ALPHA, STAGES, analytic_madelung_eV
    import numpy as np

    ctx, geometry = _run(workdir)
    stage = STAGES["molecule_dscf"]
    d = workdir / stage.name
    stage.prepare(ctx, d)
    _simulate(ctx, workdir, geometry, drop_emadel=True)
    result = stage.collect(ctx, d).results
    expected = analytic_madelung_eV(1, np.eye(3) * 20.0)
    assert expected is not None and expected > 0
    assert result["states"]["cation"]["madelung_source"] == "analytic-sc"
    assert result["states"]["cation"]["madelung_eV"] == pytest.approx(expected)
    assert any("独立复算" in w for w in result["warnings"])
