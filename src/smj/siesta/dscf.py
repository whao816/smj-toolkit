"""ΔSCF 电离势 / 电子亲和（气相垂直），可选阶段 ``molecule_dscf``。

同一几何（``molecule_opt/opt.xyz``）、同一立方超胞、同一基组/网格/XCF 下
分别做中性 / 阳离子 / 阴离子单点：

    IP = E(cation)  − E(neutral)
    EA = E(neutral) − E(anion)
    U  = IP − EA

这是**气相垂直**量，不是器件里的充电能，报告里必须区分。默认关闭
（``siesta.dscf.enabled: false``），关闭时链路与 0.3.0 完全一致。

Madelung 修正的口径（2026-11-30 按 5.4.2 源码核实）：SIESTA 对带电的立方胞
自动套用 Makov–Payne 领头项（``Src/madelung.f``：

    Emad = q² · 5.6745947 / (2 · L)          （Ry，L 为胞长，Bohr）

``5.6745947 = 2 × 2.8372974`` 是简单立方晶格的 Madelung 常数按 Ry 的写法），
并把该值**加进总能**，同时在能量分解里打印 ``siesta: Emadel = <eV>``。
因此日志里的总能 ``Etot`` / ``E_KS`` 已经是修正后的值：IP/EA 直接用它们算；
未修正的（周期镜像仍起作用）能量是 ``E − Emadel``，只作诊断量保留。
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path
from uuid import uuid4

import numpy as np

from ..checks import total_electrons
from ..errors import ConfigError, StageError
from ..junction.geometry import read_xyz
from .io import (NUM, VERSION, convergence, dump, read_json, relaxed_geometry, sha,
                 verify_files)
from .stages import (DEFAULTS, SiestaStage, _fdf, _file_digests, _sha_manifest,
                     _upstream, launch, pseudo_paths, write_script)

SCHEMA = "smj.siesta-dscf.v2"
#: CODATA 2018：1 Ry = 13.605693122994 eV。
RY_EV = 13.605693122994
#: CODATA 2018 的 Bohr 半径（Å），用于把胞长换算成原子单位。
BOHR_A = 0.529177210903
#: SIESTA ``Src/madelung.f`` 里简单立方胞的 Madelung 常数（Ry 写法，= 2×2.8372974）。
SC_ALPHA = 5.6745947
CHARGE = {"neutral": 0, "cation": 1, "anion": -1}
STATES = ("neutral", "cation", "anion")
#: 单点不该移动原子；容差只吸收 .XV 的 Bohr 坐标打印精度。
POSITION_TOLERANCE_A = 5e-6
MADELUNG_MARK = "madelung: Charged system with SC cell"
MADELUNG_NOTE = ("SIESTA 对带电立方胞自动加 Makov–Payne 领头项（Emadel），"
                 "日志里的总能已含该修正；未修正能量 = 总能 − Emadel，仅作诊断")

_ENERGY_PATTERNS = (
    ("E_KS", re.compile(r"(?im)^\s*siesta:\s*E_KS\(eV\)\s*=\s*(%s)" % NUM)),
    ("Etot_Ry", re.compile(r"(?im)^\s*siesta:\s*Etot\s*=\s*(%s)\s*Ry\b" % NUM)),
    ("Total_eV", re.compile(r"(?im)^\s*Total\s*=\s*(%s)\s*eV\b" % NUM)),
)
#: ``siesta: Emadel  =         0.925392``（单位 eV，按 5.4.2 的打印口径）。
_EMADEL = re.compile(r"(?im)^\s*siesta:\s*Emadel\s*=\s*(%s)" % NUM)
#: OUTVARS.yml 里的 ``Emadel:`` 值：SIESTA 内部能量单位 Ry。
_EMADEL_YAML = re.compile(r"(?im)^\s*Emadel:\s*(%s)" % NUM)
_CELL_SHAPE = re.compile(r"(?im)^\s*madelung:\s*Charged system with (SC|BCC|FCC) cell")
_CELL_WARNING = re.compile(r"(?im)^\s*madelung:\s*WARNING")


# --------------------------------------------------------------------------- #
# 配置
# --------------------------------------------------------------------------- #
def validate_dscf_settings(section) -> None:
    """``siesta.dscf`` 段的结构校验（在 load_config 阶段就跑）。"""
    if not isinstance(section, dict):
        raise ConfigError("siesta.dscf 必须是映射（enabled / cation_multiplicity / anion_multiplicity）")
    unknown = sorted(set(section) - {"enabled", "cation_multiplicity", "anion_multiplicity"})
    if unknown:
        raise ConfigError("未知 siesta.dscf 字段: %s" % ", ".join(unknown))
    if not isinstance(section.get("enabled", False), bool):
        raise ConfigError("siesta.dscf.enabled 必须是 true/false")
    for key in ("cation_multiplicity", "anion_multiplicity"):
        value = section.get(key)
        if value is None:
            continue
        if type(value) is not int or value < 1:
            raise ConfigError(f"siesta.dscf.{key} 必须是正整数或 null（null = 按中性多重度推）")


def resolve_states(config, xyz) -> dict[str, dict[str, int]]:
    """把配置解析成三态的 (charge, multiplicity)，含电子数奇偶校验。"""
    section = (config.siesta or {}).get("dscf") or {}
    if not section.get("enabled"):
        raise StageError("siesta.dscf.enabled=false：ΔSCF 阶段未启用")
    if getattr(config.transport, "backend", None) != "transiesta":
        raise ConfigError("siesta.dscf 只支持 SIESTA/TranSIESTA 路线（transport.backend: transiesta）")
    if int(config.molecule.charge or 0) != 0:
        raise ConfigError("molecule_dscf 要求 molecule.charge: 0（中性基态）；"
                          "带电体系的 IP/EA 需要另一次 run 定义初态")
    neutral = int(config.molecule.multiplicity or 1)
    resolved: dict[str, dict[str, int]] = {}
    for name, charge in CHARGE.items():
        if name == "neutral":
            multiplicity = neutral
        else:
            key = "cation_multiplicity" if name == "cation" else "anion_multiplicity"
            value = section.get(key)
            if value is None:
                if neutral != 1:
                    raise ConfigError(
                        "molecule.multiplicity=%d（开壳层）时必须显式给出 siesta.dscf.%s："
                        "开壳层离子的初态选择有歧义，不猜" % (neutral, key))
                value = 2
            multiplicity = int(value)
        _check_electron_state(xyz, name, charge, multiplicity)
        resolved[name] = {"charge": charge, "multiplicity": multiplicity}
    return resolved


def _check_electron_state(xyz, name, charge, multiplicity) -> None:
    try:
        electrons = int(total_electrons(read_xyz(xyz), charge))
    except KeyError as exc:
        raise ConfigError(
            "molecule_dscf: 无法计算电子数——元素 %s 不在价电子表里" % (exc.args[0],)) from exc
    if electrons <= 0:
        raise ConfigError("molecule_dscf: %s 在 charge=%+d 下电子数 %d ≤ 0"
                          % (name, charge, electrons))
    if (electrons % 2) == (multiplicity % 2):
        raise ConfigError(
            "molecule_dscf: %s 电子数 %d（charge=%+d）与 multiplicity=%d 矛盾："
            "偶数电子要求奇多重度，奇数电子要求偶多重度" % (name, electrons, charge, multiplicity))


# --------------------------------------------------------------------------- #
# 日志解析
# --------------------------------------------------------------------------- #
def parse_total_energy(log: str) -> dict:
    """按优先级取最后一次匹配的总能；全不中则报错并附日志尾部。

    取到的是 SIESTA 打印的总能，**已包含**它对带电胞自动加的 Madelung 项。
    """
    for label, pattern in _ENERGY_PATTERNS:
        matches = pattern.findall(log)
        if not matches:
            continue
        raw = float(matches[-1])
        if label == "Etot_Ry":
            return {"format": label, "raw": raw, "raw_unit": "Ry", "energy_eV": raw * RY_EV}
        return {"format": label, "raw": raw, "raw_unit": "eV", "energy_eV": raw}
    raise StageError("molecule_dscf: 无法解析总能；日志尾部 40 行：\n"
                     + "\n".join(log.splitlines()[-40:]))


def parse_emadel(log: str) -> float | None:
    """日志能量分解里 ``siesta: Emadel`` 的值（eV）；没打印时返回 None。"""
    matches = _EMADEL.findall(log)
    return float(matches[-1]) if matches else None


def cell_shape(log: str) -> str | None:
    """SIESTA 认出的带电胞形状（SC/BCC/FCC），或 None（未打印/不适用）。"""
    match = _CELL_SHAPE.search(log)
    return match[1].lower() if match else None


def parse_emadel_yaml(path: Path) -> float | None:
    """OUTVARS.yml 的 ``Emadel``（Ry）→ eV；文件不存在或没有该键时返回 None。"""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    match = _EMADEL_YAML.search(text)
    return float(match[1]) * RY_EV if match else None


def analytic_madelung_eV(charge: int, cell_A) -> float | None:
    """按 SIESTA 的公式独立复算 SC 胞的 Emadel（充电荷绝对值必为 1）。

    只在日志与 OUTVARS.yml 都拿不到数值时兜底；胞不是立方时返回 None。
    """
    cell = np.asarray(cell_A, dtype=float)
    if cell.shape != (3, 3):
        return None
    lengths = np.linalg.norm(cell, axis=1)
    if np.ptp(lengths) > 1e-6 or np.abs(np.dot(cell[0], cell[1])) > 1e-6:
        return None
    length_bohr = float(lengths[0]) / BOHR_A
    if length_bohr <= 0:
        return None
    return abs(charge) ** 2 * SC_ALPHA / (2.0 * length_bohr) * RY_EV


# --------------------------------------------------------------------------- #
# 几何一致性
# --------------------------------------------------------------------------- #
def _delta_in_cell(reference, positions, cell) -> float:
    """最大位移（Å），按晶格平移取最小像——单点即使被 wrap 也不该算移动。"""
    frac = (np.asarray(positions, dtype=float) - np.asarray(reference, dtype=float)) @ np.linalg.inv(
        np.asarray(cell, dtype=float))
    return float(np.abs((frac - np.round(frac)) @ np.asarray(cell, dtype=float)).max())


# --------------------------------------------------------------------------- #
# 阶段
# --------------------------------------------------------------------------- #
class MoleculeDscf(SiestaStage):
    name = "molecule_dscf"
    label = "dscf"
    depends = ("molecule_opt",)
    needs_submit = True
    fdf = "neutral.fdf"
    raw = ("neutral.out", "cation.out", "anion.out",
           "neutral.XV", "cation.XV", "anion.XV")
    outputs = ("dscf.json",)
    input_hint = "optimized molecule (three charged single points)"

    def prepare(self, ctx, stage_dir):
        opts = DEFAULTS | ctx.config.siesta
        mol_dir, mol = _upstream(ctx, "molecule_opt", "molecule.json", ["opt.xyz"])
        xyz = mol_dir / "opt.xyz"
        states = resolve_states(ctx.config, xyz)
        atoms = read_xyz(xyz)
        base = read_json(mol_dir / "geometry.json")
        if ([a.element for a in atoms] != list(base["elements"])
                or len(atoms) != len(base["elements"])):
            raise StageError("molecule_opt/opt.xyz 与 geometry.json 的原子顺序/元素不一致")
        geom = {"elements": [a.element for a in atoms],
                "positions": [list(a.coord()) for a in atoms],
                "cell": [list(row) for row in base["cell"]]}
        spin = "collinear" if any(s["multiplicity"] > 1 for s in states.values()) else "unpolarized"

        stage_dir.mkdir(parents=True, exist_ok=True)
        pseudos = pseudo_paths(ctx, geom["elements"])
        names = {e: e + p.suffix.lower() for e, p in pseudos.items()}
        for element, path in pseudos.items():
            if path.resolve() != (stage_dir / names[element]).resolve():
                shutil.copyfile(path, stage_dir / names[element])
        dump(stage_dir / "geometry.json", geom)

        fdfs = []
        for name in STATES:
            spec = states[name]
            extra = ["MD.Steps 0", f"NetCharge {spec['charge']}"]
            if spec["multiplicity"] > 1:
                extra += ["Spin.Fix true", f"Spin.Total {spec['multiplicity'] - 1}"]
            lines = _fdf(opts, geom, names, name, [1, 1, 1], spin) + extra
            (stage_dir / f"{name}.fdf").write_text(
                "\n".join(lines) + "\n", encoding="utf-8", newline="\n")
            fdfs.append(f"{name}.fdf")

        protocol = {"version": VERSION, "spin": spin, "attempt": uuid4().hex,
                    "pseudo_sources": {e: str(p) for e, p in pseudos.items()},
                    "states": {name: dict(states[name]) for name in STATES},
                    "opt_xyz_sha256": sha(xyz),
                    "molecule": {"charge": int(ctx.config.molecule.charge or 0),
                                 "multiplicity": int(ctx.config.molecule.multiplicity or 1),
                                 "files": dict(mol.get("files") or {})},
                    "cell_A": float(np.diag(np.asarray(geom["cell"], dtype=float))[0]),
                    "charge_treatment": ("periodic compensating background; cubic molecular "
                                         "Madelung correction requested"),
                    "files": _file_digests(stage_dir, [*fdfs, "geometry.json", *names.values()])}
        dump(stage_dir / "protocol.json", protocol)
        inputs = [*fdfs, "geometry.json", *names.values(), "protocol.json"]
        (stage_dir / "input.sha256").write_text(
            "".join(f"{sha(stage_dir / n)}  {n}\n" for n in inputs),
            encoding="ascii", newline="\n")

        lines = ["sha256sum -c input.sha256"]
        for name in STATES:
            lines.append(launch(ctx, "siesta", f"{name}.fdf", stage=self.name, output=f"{name}.out"))
            # OUTVARS.yml 是复用文件名，三次运行会互相覆盖；按态改名留档，
            # 作为 Emadel 的第二来源（日志缺失时用）。
            lines.append(f"if [ -f OUTVARS.yml ]; then mv OUTVARS.yml {name}.OUTVARS.yml; fi")
        lines.append("sha256sum " + " ".join(["input.sha256", *self.raw]) + " > output.sha256")
        clean = [*self.remote_files]
        for label in STATES:
            clean += [f"{label}.DM", f"{label}.XV", f"{label}.CG", f"{label}.TSDE"]
        clean.append("0_NORMAL_EXIT")
        script = write_script(ctx, stage_dir, self.name, lines, clean)
        notes = ["ΔSCF：%s（%s）" % (
            " / ".join(f"{n} charge={states[n]['charge']:+d} mult={states[n]['multiplicity']}"
                       for n in STATES),
            "、".join(fdfs))]
        return self.prepared(ctx, stage_dir,
                             inputs=[stage_dir / n for n in (*inputs, "input.sha256")] + [script],
                             commands=[f"sbatch {script.name}"], notes=notes)

    def collect(self, ctx, stage_dir):
        protocol = read_json(stage_dir / "protocol.json")
        inputs = _sha_manifest(stage_dir / "input.sha256", [*protocol["files"], "protocol.json"])
        verify_files(stage_dir, protocol)
        outputs = _sha_manifest(stage_dir / "output.sha256", ["input.sha256", *self.raw])
        geom = read_json(stage_dir / "geometry.json")
        cell = np.asarray(geom["cell"], dtype=float)
        reference = np.asarray(geom["positions"], dtype=float)

        states: dict[str, dict] = {}
        for name in STATES:
            log = (stage_dir / f"{name}.out").read_text(encoding="utf-8", errors="replace")
            conv = convergence(log)
            energy = parse_total_energy(log)
            atoms, cell_used = relaxed_geometry(stage_dir / f"{name}.XV", geom)
            positions = np.asarray([a.coord() for a in atoms], dtype=float)
            drift = _delta_in_cell(reference, positions, cell_used)
            if drift > POSITION_TOLERANCE_A:
                raise StageError(
                    f"molecule_dscf: {name} 的几何相对 opt.xyz 移动了 {drift:.3e} Å"
                    f"（单点不应移动原子，容差 {POSITION_TOLERANCE_A:.0e} Å）")
            if name != "neutral":
                reference = positions  # 三态两两比较：以上一态为参照
            charge = int(protocol["states"][name]["charge"])

            madelung = None
            source = None
            if charge != 0:
                shape = cell_shape(log)
                if shape is None or _CELL_WARNING.search(log):
                    raise StageError(
                        f"molecule_dscf: {name} 日志显示 SIESTA 没有套用立方胞 Madelung "
                        f"修正（{MADELUNG_MARK!r} 缺失或带 WARNING）")
                madelung = parse_emadel(log)
                if madelung is not None:
                    source = "log"
                else:
                    madelung = parse_emadel_yaml(stage_dir / f"{name}.OUTVARS.yml")
                    if madelung is not None:
                        source = "outvars"
                    else:
                        madelung = analytic_madelung_eV(charge, cell_used)
                        if madelung is None:
                            raise StageError(
                                f"molecule_dscf: {name} 的 Madelung 修正值既不在日志/"
                                f"OUTVARS.yml 里，也无法按非立方胞复算")
                        source = "analytic-sc"

            states[name] = {
                "charge": charge,
                "multiplicity": int(protocol["states"][name]["multiplicity"]),
                "geometry_sha256": sha(stage_dir / f"{name}.XV"),
                # SIESTA 的 Etot 已含 Madelung 项——这就是修正后的（孤立）能量。
                "energy_eV": energy["energy_eV"],
                "energy_uncorrected_eV": (energy["energy_eV"] - madelung
                                          if madelung is not None else None),
                "energy_format": energy["format"],
                "madelung_eV": madelung,
                "madelung_source": source,
                "scf_iterations": conv["scf_iterations"],
                "moment_muB": conv["final_moment_muB"],
                "converged": conv["scf_converged"],
            }

        neutral = states["neutral"]["energy_eV"]
        ip = states["cation"]["energy_eV"] - neutral
        ea = neutral - states["anion"]["energy_eV"]
        uncorrected = {name: states[name]["energy_uncorrected_eV"] for name in ("cation", "anion")}
        if any(value is None for value in uncorrected.values()):
            ip0 = ea0 = u0 = None
        else:
            ip0 = uncorrected["cation"] - neutral
            ea0 = neutral - uncorrected["anion"]
            u0 = ip0 - ea0

        warnings = []
        if ea < 0:
            warnings.append(
                "EA < 0（阴离子在本基组下没有束缚）：ΔSCF 的 EA 对弥散函数非常敏感，"
                "DZP 类基组常给出负值；要报 EA 请先扩基并复核阴离子收敛态")
        madelungs = [states[n]["madelung_eV"] for n in ("cation", "anion")]
        if None not in madelungs and abs(madelungs[0] - madelungs[1]) > 1e-6:
            warnings.append("阳/阴离子的 Emadel 不一致（%.6f vs %.6f eV）：三态胞或电荷不同，"
                            "IP/EA 的修正口径要复核" % (madelungs[0], madelungs[1]))
        if any(states[n]["madelung_source"] == "analytic-sc" for n in ("cation", "anion")):
            warnings.append("部分态的 Emadel 是按 SIESTA 公式独立复算的（日志与 OUTVARS.yml "
                            "都没有数值），与代码实际加进总能的项可能有末位差异")

        result = {
            "schema": SCHEMA,
            "states": states,
            "ip_eV": ip, "ea_eV": ea, "u_eV": ip - ea,
            "ip_uncorrected_eV": ip0, "ea_uncorrected_eV": ea0, "u_uncorrected_eV": u0,
            "madelung_applied": all(states[n]["madelung_eV"] is not None
                                    for n in ("cation", "anion")),
            "madelung_note": MADELUNG_NOTE,
            "warnings": warnings,
            "scope": "气相垂直 IP/EA（单点、同一立方超胞），不是器件里的充电能",
            "protocol": {
                "siesta_version": VERSION, "xc": "GGA-PBE",
                "mesh_cutoff_ry": float(ctx.config.siesta.get("mesh_cutoff_ry", DEFAULTS["mesh_cutoff_ry"])),
                "basis": dict(ctx.config.siesta.get("basis") or {}),
                "spin": protocol["spin"],
                "cell_A": protocol["cell_A"],
                "vacuum_ang": float(DEFAULTS["molecule_vacuum_ang"]),
                "source_geometry": "molecule_opt/opt.xyz",
                "opt_xyz_sha256": protocol["opt_xyz_sha256"],
            },
            "spin": protocol["spin"],
            "files": inputs | outputs,
            "attempt": protocol["attempt"],
        }
        note = ("ΔSCF IP=%.4f eV、EA=%.4f eV（Emadel 已由 SIESTA 加进总能；"
                % (ip, ea))
        if ip0 is None:
            note += "未修正口径不可用）"
        else:
            note += "未修正口径 IP=%.4f、EA=%.4f）" % (ip0, ea0)
        notes = [note]
        notes.extend(warnings)
        collected = self.finish(ctx, stage_dir, result, "dscf.json")
        collected.notes.extend(notes)
        return collected


STAGES = {MoleculeDscf.name: MoleculeDscf()}
