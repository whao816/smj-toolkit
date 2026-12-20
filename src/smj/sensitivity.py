"""敏感性扫描计划（C12）：只展开变体、估资源，不提交任何作业。

与 ``src/smj/scan.py`` 的分工：

- ``scan.py`` 是通用机件（轴解析、变体展开、写盘自检、对照判定）；
- 这里只加两件 C12 特有的事：**分类守门**（只接受 C11 的 ``scannable`` 轴）
  与**资源粗估**（``resources.py`` 的实测锚点外推），并写出计划正文。

AGENTS.md 禁止默认加跑"敏感性扫描"；本命令只写计划，不提交、不排队。用户
看完计划后自己决定跑哪些变体（``smj run -c <variant>/smj.yaml``）。
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from .config import load_config
from .junction.geometry import read_xyz
from .parameter_classes import PARAMETERS, SCANNABLE
from .resources import SMJ_STAGES, estimate_smj_resources
from .scan import ScanError, build_plan, write_plan

SCHEMA = "smj.sensitivity-plan.v1"
#: 变体上限：每个变体是一次完整链，超过这个数应先缩小轴或档位。
DEFAULT_MAX_VARIANTS = 32
#: 物理收敛轴：能扫，但差值不是"数值噪声"，C13 要单独裁决。
PHYSICAL_AXES = frozenset({"electrode.nlayers", "electrode.au_per_electrode"})


class SensitivityError(ValueError):
    """敏感性计划不合法（轴不可扫、变体太多、配置读不回来）。"""


def _scannable_keys() -> list[str]:
    return sorted(key for key, info in PARAMETERS.items() if info.kind == SCANNABLE)


def guard_axes(axes: list[tuple[str, list[object]]]) -> None:
    """只放行 C11 标为 ``scannable`` 的轴；其余给出依据并拒绝。"""
    if not axes:
        raise SensitivityError("至少要给一个 --axis")
    allowed = _scannable_keys()
    for key, _values in axes:
        info = PARAMETERS.get(key)
        if info is None:
            if key.startswith("siesta.contact."):
                raise SensitivityError(
                    "轴 %s 是接触几何，不是数值旋钮；请用 smj contacts plan" % key)
            raise SensitivityError(
                "轴 %s 不在参数分类表里；先在 src/smj/parameter_classes.py 登记" % key)
        if info.kind != SCANNABLE:
            raise SensitivityError(
                "轴 %s 属于 %s（%s），不能作敏感性扫描轴；可扫轴：%s"
                % (key, info.kind, info.source or "无依据", ", ".join(allowed)))


def _natoms(config: dict) -> int | None:
    xyz = (config.get("molecule") or {}).get("xyz")
    if not xyz:
        return None
    try:
        return len(read_xyz(str(xyz)))
    except (OSError, ValueError):
        return None


def _resources(atoms: int | None) -> tuple[dict, float | None]:
    """按四个生产阶段粗估；本地阶段没有 core_h，不计入合计。"""
    if atoms is None:
        return {}, None
    stages: dict[str, dict] = {}
    core_h = 0.0
    for stage in SMJ_STAGES:
        estimate = estimate_smj_resources(stage, atoms)
        stages[stage] = {
            key: estimate[key]
            for key in ("walltime", "time_limit", "mem", "ntasks", "core_h", "capped")
            if key in estimate
        }
        if "core_h" in estimate:
            core_h += float(estimate["core_h"])
    return stages, round(core_h, 2)


def plan_sensitivity(base_path: Path, axes: list[tuple[str, list[object]]],
                     out_dir: Path, *, max_variants: int = DEFAULT_MAX_VARIANTS) -> dict:
    """展开变体并写 ``scan.json`` / ``sensitivity.json`` / ``plan.md``。"""
    guard_axes(axes)
    config = load_config(base_path)
    for key, _ in axes:
        if config.transport.backend == "transiesta" and key != "transport.energy_window":
            raise SensitivityError(f"{key} 不作用于 TranSIESTA 求解器")
        if key == "molecule.opt_force_threshold" and config.molecule.opt_engine != "aims":
            raise SensitivityError(f"{key} 只作用于 FHI-aims 分子优化")
    if max_variants < 1:
        raise SensitivityError("--max-variants 必须 >= 1")
    count = math.prod(len(values) for _key, values in axes)
    if count > max_variants:
        raise SensitivityError(
            "会展开 %d 个变体，超过上限 %d；减少轴/档位或提高 --max-variants"
            % (count, max_variants))
    try:
        plan = build_plan(Path(base_path), axes, Path(out_dir))
        manifest = write_plan(plan)
    except ScanError as exc:
        raise SensitivityError(str(exc)) from exc

    warnings: list[str] = [
        "本命令只写计划，不提交任何作业；要跑请用 smj run -c <变体>/smj.yaml",
        "资源估计来自 resources.py 的实测锚点外推，是下界；排队与 SCF 轮数可能更长",
    ]
    for key in sorted(PHYSICAL_AXES & {axis["key"] for axis in plan["axes"]}):
        warnings.append(
            "轴 %s 是物理收敛轴（改变电极尺寸/原子数），差值不是数值噪声；"
            "C13 是否纳入要单独裁决" % key)
    backend = str((plan["variants"][0]["config"].get("transport") or {}).get(
        "backend", ""))
    estimate_aims = backend in ("", "aitranss")
    if not estimate_aims:
        warnings.append(
            "当前 transport.backend=%s；resources.py 只估 AIMS 四阶段（molecule_opt / "
            "aims_tip_relax / aims_scf / aitranss_te），SIESTA 链的机时需自行折算"
            % backend)

    variants: list[dict] = []
    missing_atoms = False
    total_core_h = 0.0
    all_estimated = True
    for variant in plan["variants"]:
        atoms = _natoms(variant["config"])
        if atoms is None:
            missing_atoms = True
        stages, core_h = _resources(atoms) if estimate_aims else ({}, None)
        if core_h is None:
            all_estimated = False
        else:
            total_core_h += core_h
        variants.append({
            "index": variant["index"],
            "name": variant["name"],
            "values": variant["values"],
            "config": str(Path(out_dir) / variant["name"] / "smj.yaml"),
            "run_dir": variant["run_dir"],
            "natoms": atoms,
            "resources": stages,
            "core_h": core_h,
        })
    if missing_atoms:
        warnings.append("部分变体的 molecule.xyz 读不出原子数，资源未估（记 None，不猜）")

    payload = {
        "schema": SCHEMA,
        "base": str(Path(base_path)),
        "out_dir": str(Path(out_dir)),
        "manifest": str(manifest),
        "axes": [
            {
                "key": axis["key"],
                "values": axis["values"],
                "class": SCANNABLE,
                "source": PARAMETERS[axis["key"]].source,
                "scan": PARAMETERS[axis["key"]].scan,
            }
            for axis in plan["axes"]
        ],
        "variants": variants,
        "totals": {
            "variants": len(variants),
            "core_h": round(total_core_h, 2) if all_estimated else None,
            "estimated_variants": sum(1 for item in variants if item["core_h"] is not None),
        },
        "warnings": warnings,
    }
    out = Path(out_dir)
    (out / "sensitivity.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8", newline="\n")
    (out / "plan.md").write_text(render_plan(payload) + "\n",
                                 encoding="utf-8", newline="\n")
    return payload


def _fmt_values(values: dict[str, object]) -> str:
    return "；".join("%s=%s" % (key, value) for key, value in values.items())


def render_plan(payload: dict) -> str:
    """人读计划：轴、变体、资源合计、警告、下一步。"""
    lines = [
        "# 敏感性扫描计划（只计划，不提交）",
        "",
        "- 基线：`%s`" % payload["base"],
        "- 输出：`%s`" % payload["out_dir"],
        "- 变体：%d" % payload["totals"]["variants"],
        "",
        "## 轴",
        "",
        "| 轴 | 类别 | 取值 | 依据 |",
        "| --- | --- | --- | --- |",
    ]
    for axis in payload["axes"]:
        lines.append("| `%s` | %s | %s | %s |" % (
            axis["key"], axis["class"], axis["values"],
            axis["source"] or "（无）"))
    lines += ["", "## 变体", "",
              "| # | 取值 | 原子数 | core_h |", "| --- | --- | --- | --- |"]
    for variant in payload["variants"]:
        lines.append("| %03d | %s | %s | %s |" % (
            variant["index"], _fmt_values(variant["values"]),
            variant["natoms"] if variant["natoms"] is not None else "-",
            variant["core_h"] if variant["core_h"] is not None else "-"))
    totals = payload["totals"]
    lines += ["", "## 资源合计", "",
              "- 变体：%d" % totals["variants"],
              "- core·h：%s" % (totals["core_h"] if totals["core_h"] is not None else "未估全"),
              "- 已估变体：%d" % totals["estimated_variants"]]
    if payload["warnings"]:
        lines += ["", "## 警告", ""]
        lines += ["- %s" % warning for warning in payload["warnings"]]
    lines += ["", "## 下一步", "",
              "1. 检查轴取值与物理含义，确认每个变体都是用户点名要跑的；",
              "2. 逐个提交：`smj run -c <变体目录>/smj.yaml --from ... --to ...`；",
              "3. 收集后用 `scripts/scan_convergence.py compare` 或 C13 的 Sobol 脚本分析。"]
    return "\n".join(lines)
