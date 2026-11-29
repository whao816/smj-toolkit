#!/usr/bin/env python
"""收敛扫描：把「改一个参数重跑一遍」变成可复现的矩阵 + 对照表。

用法::

    # 1) 只出计划：按轴生成变体目录，每个目录一份独立 smj.yaml
    python scripts/scan_convergence.py plan smj.yaml \
        --axis electrode.nlayers=3,4,5 \
        --axis cluster.species_dir=/data/species/light,/data/species/tight \
        --out scan/ --pyramid electrode.au_per_electrode=20,30

    # 2) 真跑（必须有 --yes；AGENTS.md：只跑用户点名的计算）
    python scripts/scan_convergence.py run scan/scan.json --yes

    # 3) 汇总：读各变体的 junction_analyze/results.json（旧 analysis.json 回退），
    #    给逐轴、逐切片的收敛判定
    python scripts/scan_convergence.py compare scan/scan.json

设计取舍：

- **不猜物理**。脚本只认 ``section.key=值1,值2`` 这种点路径覆盖，具体拿哪些轴
  收敛（层数/团簇尺寸/基组档位/能量窗）由调用者按体系决定。
- **基组档位就是路径**。FHI-aims 的 tier 不是配置键，而是 ``cluster.species_dir``
  （或 ``paths.species_defaults``）指向不同物种目录，所以轴值写成目录路径即可；
  ``paths.species_dir`` 只是 ``paths.species_defaults`` 的兼容别名。
- **变体配置必须能读回来**。轴键先按 ``load_config`` 的字段表校验；路径值在
  计划里绝对化，写盘后再回读自检，避免"轴写了但没生效"的假收敛。
- **默认只写计划**。``plan`` 从不提交作业；``run`` 需要 ``--yes``，并且逐条打印
  实际执行的命令，方便先看一眼再决定。
- 变体的 ``smj.yaml`` 各自带 ``run.name`` 与 ``run.dir: run``，互不覆盖状态；
  ``scan.json`` 记录每个变体的真实 ``run_dir``（由 run/dir 规则算出）。

本文件只是 ``smj.scan`` 的薄包装：纯计算与写盘都在包里（安装态也能 import），
这里保留命令行外壳与按路径导入的兼容性。
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from smj.config import ConfigError, known_keys, load_config  # noqa: E402,F401
from smj.scan import (  # noqa: E402,F401  (re-exported for path-loaded callers)
    CONTACT_KEYS,
    CONTACT_SIDES,
    DEFAULT_TOL,
    LEGACY_ANALYSIS,
    METRICS,
    PATH_KEYS,
    SCHEMA,
    STAGE_RESULTS,
    ScanError,
    axis_problem,
    build_plan,
    compare_axis,
    get_path,
    load_manifest,
    parse_axis,
    set_path,
    table,
    typed,
    variant_metrics,
    write_plan,
)


def cmd_plan(args: argparse.Namespace) -> int:
    axes = [parse_axis(text) for text in args.axis]
    constants = {}
    for item in args.set or []:
        key, _, raw = item.partition("=")
        constants[key.strip()] = typed(raw)
    plan = build_plan(Path(args.config), axes, Path(args.out), constants=constants)
    manifest = write_plan(plan)
    print("扫描计划: %s（%d 个变体）" % (manifest, len(plan["variants"])))
    for variant in plan["variants"]:
        print("  %-40s %s" % (variant["name"],
                              ", ".join("%s=%s" % kv for kv in variant["values"].items())))
    print("\n下一步: python scripts/scan_convergence.py run %s --yes" % manifest)
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    plan = load_manifest(Path(args.manifest))
    commands = []
    for variant in plan["variants"]:
        config_path = variant.get("config") or str(Path(variant["dir"]) / "smj.yaml")
        command = [sys.executable, "-m", "smj.cli", "run", "-c", config_path]
        if args.from_stage:
            command += ["--from", args.from_stage]
        if args.to_stage:
            command += ["--to", args.to_stage]
        commands.append(command)
    if not args.yes:
        print("以下命令尚未执行（加 --yes 才真跑；AGENTS.md：只跑用户点名的计算）：")
        for command in commands:
            print("  " + " ".join(command))
        return 0
    failed = 0
    for variant, command in zip(plan["variants"], commands):
        print("== %s ==" % variant["name"])
        result = subprocess.run(command)
        if result.returncode != 0:
            failed += 1
            print("  失败（退出码 %d），继续下一个变体" % result.returncode)
    print("\n完成: %d/%d 个变体成功" % (len(commands) - failed, len(commands)))
    return 0 if failed == 0 else 1


def cmd_compare(args: argparse.Namespace) -> int:
    plan = load_manifest(Path(args.manifest))
    rows = []
    for variant in plan["variants"]:
        rows.append({"name": variant["name"], "values": variant["values"],
                     "metrics": variant_metrics(variant)})
    print(table(plan, rows))
    print()
    for axis in plan["axes"]:
        result = compare_axis(axis, rows, args.tolerance)
        print("%s: %s（阈值 %.0f%%）" % (result["axis"], result["verdict"],
                                         result["tolerance"] * 100))
        for change in result["changes"]:
            status = change.get("status")
            if status is not None:
                reason = {"missing": "缺分析结果", "unmatched": "缺少对应的切片",
                          "incomplete": "结果不可用", "empty": "指标全空"}.get(status, status)
                print("  %s → %s: %s" % (change["from"], change["to"], reason))
            else:
                print("  %s → %s: 最大相对变化 %.2e%s（%d 个切片）"
                      % (change["from"], change["to"],
                         change["worst_relative_change"],
                         "" if change["converged"] else "  ← 未收敛",
                         change.get("slices", 1)))
    if args.json:
        print(json.dumps({"table": rows, "axes": [
            compare_axis(axis, rows, args.tolerance) for axis in plan["axes"]]},
            ensure_ascii=False, indent=2))
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="scan_convergence", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    subs = parser.add_subparsers(dest="command", required=True)

    plan = subs.add_parser("plan", help="按轴展开变体并写 scan.json（不提交任何作业）")
    plan.add_argument("config", help="基线 smj.yaml")
    plan.add_argument("--axis", action="append", required=True, metavar="KEY=V1,V2",
                      help="扫描轴，可重复，例如 --axis electrode.nlayers=3,4,5")
    plan.add_argument("--set", action="append", metavar="KEY=VALUE",
                      help="所有变体共用的常量覆盖，可重复")
    plan.add_argument("-o", "--out", default="scan", metavar="DIR", help="输出目录（默认 scan/）")
    plan.set_defaults(handler=cmd_plan)

    run = subs.add_parser("run", help="按顺序执行变体（需要 --yes）")
    run.add_argument("manifest", help="scan.json")
    run.add_argument("--from", dest="from_stage", default=None, help="smj run --from")
    run.add_argument("--to", dest="to_stage", default=None, help="smj run --to")
    run.add_argument("--yes", action="store_true", help="确认真的提交/执行")
    run.set_defaults(handler=cmd_run)

    compare = subs.add_parser("compare", help="汇总各变体的 S/G/ZT 并给逐轴收敛判定")
    compare.add_argument("manifest", help="scan.json")
    compare.add_argument("--tolerance", type=float, default=DEFAULT_TOL,
                         help="相邻两档的判收敛阈值（相对，默认 0.05）")
    compare.add_argument("--json", action="store_true", help="额外打印 JSON")
    compare.set_defaults(handler=cmd_compare)

    args = parser.parse_args(argv)
    try:
        return args.handler(args)
    except ScanError as exc:
        print("错误: %s" % exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
