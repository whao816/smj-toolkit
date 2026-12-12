#!/usr/bin/env python
"""生成 ``docs/reference.md``：CLI、配置默认值、阶段产物、判据、状态与退出码。

为什么要有它
------------
这些表以前手抄在 ``docs/smj-计算流程梳理.md`` 里，代码一改就漂（2026-12 的
核对里查出 60+ 处不一致）。这里把"能机器读出来的事实"集中生成一份参考表：

* CLI 子命令与参数 → ``argparse`` 反解；
* ``RunConfig`` 默认值 → ``dataclasses.fields`` 递归；
* 各阶段依赖/是否远端/脚本/产物 → 阶段注册表；
* 判据注册表 → ``smj.junction.criteria.CRITERIA``；
* 阶段序/状态/退出码 → ``smj.state`` 与 ``smj.cli``。

用法::

    python scripts/gen_docs.py            # 重写 docs/reference.md
    python scripts/gen_docs.py --check    # 只校验（CI 用），过期退出 1
"""
from __future__ import annotations

import argparse
import dataclasses
import sys
from pathlib import Path
from typing import Any, Iterable, get_type_hints

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

OUT = ROOT / "docs" / "reference.md"


# --------------------------------------------------------------------------- #
# 小工具
# --------------------------------------------------------------------------- #
def _cell(value: Any) -> str:
    text = " ".join(str(value).split())  # 压平换行，表格不断行
    return text.replace("|", "\\|") or "—"


def _table(headers: Iterable[str], rows: Iterable[Iterable[Any]]) -> list[str]:
    headers = list(headers)
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join("---" for _ in headers) + "|"]
    lines.extend("| " + " | ".join(_cell(v) for v in row) + " |" for row in rows)
    return lines


def _fmt(value: Any) -> str:
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, str):
        return value
    text = repr(value)
    return text if len(text) <= 60 else text[:57] + "…"


def _subparsers(parser: argparse.ArgumentParser):
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            return action
    return None


def _required(action: argparse.Action) -> bool:
    """该参数在命令行上是否必须给出。

    不直接读 ``action.required``：位置参数 ``nargs="*"`` 在 Python 3.10/3.11
    被 argparse 标成 required=True（3.12 起才是 False），照抄会让生成的
    docs/reference.md 随跑脚本的解释器版本漂移。按语义自己判：可选参数看
    ``required``；位置参数只有 ``?``/``*`` 可以省略。
    """
    if action.option_strings:
        return bool(action.required)
    return action.nargs not in ("?", "*")


def _option_rows(command: str, parser: argparse.ArgumentParser) -> list[tuple[str, str, str]]:
    rows: list[tuple[str, str, str]] = []
    for action in parser._actions:
        if isinstance(action, (argparse._HelpAction, argparse._SubParsersAction)):
            continue
        if action.option_strings:
            label = ", ".join("`%s`" % opt for opt in action.option_strings)
        else:
            label = "`%s`" % action.dest
        if _required(action):
            label += "（必填）"
        rows.append((command, label, action.help or ""))
    return rows or [(command, "—", "（无参数）")]


# --------------------------------------------------------------------------- #
# 各节
# --------------------------------------------------------------------------- #
def render_cli() -> list[str]:
    from smj.cli import build_parser

    parser = build_parser()
    subs = _subparsers(parser)
    assert subs is not None, "smj.cli 不再有子命令？"

    lines = ["## 1. CLI 子命令", "",
             "全局参数写在子命令之前（``smj --config ... <子命令>``）：", ""]
    globals_rows = []
    for action in parser._actions:
        if action is subs or isinstance(action, argparse._HelpAction):
            continue
        label = ", ".join("`%s`" % opt for opt in action.option_strings) or action.dest
        globals_rows.append((label, action.help or ""))
    lines.extend(_table(["参数", "说明"], globals_rows))
    lines.extend(["", "子命令：", ""])

    helps = {choice.dest: choice.help or "" for choice in subs._choices_actions}
    rows: list[tuple[str, str, str]] = []
    for name, sub in subs.choices.items():
        nested = _subparsers(sub)
        if nested is not None:
            names = ", ".join("`%s %s`" % (name, n) for n in nested.choices)
            rows.append(("`smj %s`" % name, "—", "子命令: %s" % names))
            for sub_name, sub_parser in nested.choices.items():
                rows.extend(_option_rows("`smj %s %s`" % (name, sub_name), sub_parser))
        else:
            rows.extend(_option_rows("`smj %s`" % name, sub))
    lines.extend(_table(["命令", "参数", "说明"], rows))
    return lines


def render_defaults() -> list[str]:
    from smj.config import TIP_DIRECTIONS, RunConfig

    #: 有取值约束的字段：默认值后面补合法取值。取值直接复用 load_config 的元组，
    #: 不在这里另抄一份，免得代码加了可选值、文档还停在旧的。
    field_choices = {"electrode.tip_direction": TIP_DIRECTIONS}

    rows: list[tuple[str, str]] = []

    def walk(cls: type, prefix: str) -> None:
        hints = get_type_hints(cls)
        for field in dataclasses.fields(cls):
            name = prefix + field.name
            typ = hints.get(field.name)
            if dataclasses.is_dataclass(typ):
                walk(typ, name + ".")
                continue
            if field.default is not dataclasses.MISSING:
                value: Any = field.default
            elif getattr(field, "default_factory", dataclasses.MISSING) is not dataclasses.MISSING:
                try:
                    value = field.default_factory()
                except Exception:  # pragma: no cover - 默认工厂不应失败
                    value = "<?>"
            else:
                value = None
            text = _fmt(value)
            choices = field_choices.get(name)
            if choices:
                others = [choice for choice in choices if choice != value]
                if others:
                    text += "（可选 %s）" % " / ".join(others)
            rows.append((name, text))

    walk(RunConfig, "")
    return ["## 2. 配置默认值（``RunConfig``）", "",
            "由 `dataclasses.fields` 生成；`<必填>` 表示没有默认值（yaml 里必须给）。", "",
            *_table(["字段", "默认值"], rows)]


def render_stages() -> list[str]:
    from smj.siesta import get_stage
    from smj.stages import all_stages
    from smj.state import LEGACY_STAGES, SIESTA_STAGE_ORDER, THERMAL_STAGE_ORDER

    rows: list[tuple[str, ...]] = []
    for stage in all_stages():
        if stage.name in THERMAL_STAGE_ORDER:
            chain = "热导"
        elif stage.name in LEGACY_STAGES:
            chain = "A 链（遗留）"
        else:
            chain = "A 链"
        rows.append((chain, "`%s`" % stage.name,
                     ", ".join(stage.depends) or "—",
                     "是" if stage.needs_submit else "否",
                     "`%s`" % stage.script if stage.script else "—",
                     ", ".join(stage.outputs) or "—"))
    for name in SIESTA_STAGE_ORDER:
        stage = get_stage(name)
        rows.append(("SIESTA", "`%s`" % stage.name,
                     ", ".join(stage.depends) or "—",
                     "是" if stage.needs_submit else "否",
                     "`%s`" % stage.script if stage.script else "—",
                     ", ".join(stage.outputs) or "—"))
    return ["## 3. 阶段与产物", "",
            "产物相对 `<run>/<stage>/`；脚本名为远端作业脚本（`sub_*.sh`）。", "",
            *_table(["链", "阶段", "依赖", "远端提交", "脚本", "产物"], rows)]


def render_criteria() -> list[str]:
    from smj.junction.criteria import CRITERIA, KNOWN_GAPS

    rows = []
    for entry in CRITERIA:
        source = entry.get("source") or {}
        rows.append(("`%s`" % entry["name"],
                     entry.get("kind", ""),
                     entry.get("gate", ""),
                     entry.get("emitter", ""),
                     "是" if entry.get("implemented") else "否",
                     source.get("doi") or "—",
                     entry.get("note", "")))
    lines = ["## 4. 判据注册表（``smj.junction.criteria``）", "",
             "`gate=error` 判失败，`gate=warn` 只给提示；"
             "`emitter` 说明该判据由谁发射：`run_criteria`（`evaluate_run_criteria`）、"
             "`validate`（`validate_junction_run` / 声子检查）、"
             "`stage_collect`（阶段 collect 闸门）、`manual`（需人工判读）；"
             "`KNOWN_GAPS`（无标定来源、暂列豁免的 physical 判据；2026-12-12 已清零，"
             "新增无源 physical 即 lint 失败）：", "",
             _cell(", ".join(sorted(KNOWN_GAPS)) or "—（无）"), "",
             *_table(["判据", "类别", "gate", "发射器", "已实现", "来源 DOI", "说明"], rows)]
    return lines


def render_states() -> list[str]:
    from smj.cli import EXIT_FAILED, EXIT_OK, EXIT_UNFINISHED
    from smj.state import (DONE_STATUSES, LEGACY_STAGES, LOCAL_STAGES, OPTIONAL_STAGES,
                           REMOTE_STAGES, SIESTA_STAGE_ORDER, STAGE_ORDER, STATUSES,
                           THERMAL_STAGE_ORDER)

    def inline(values: Iterable[str]) -> str:
        return " → ".join("`%s`" % v for v in values)

    lines = ["## 5. 阶段序、状态与退出码", "",
             "阶段序（`smj run` 按此推进）：", "",
             "- A 链: " + inline(STAGE_ORDER),
             "- SIESTA 链: " + inline(SIESTA_STAGE_ORDER),
             "- 热导链（`smj thermal`）: " + inline(THERMAL_STAGE_ORDER),
             "- 可选阶段: " + ", ".join("`%s`（依赖 `%s`）" % (k, v)
                                        for k, v in OPTIONAL_STAGES.items()),
             "- 遗留阶段: " + inline(LEGACY_STAGES),
             "- 远端阶段: " + inline(REMOTE_STAGES),
             "- 本地阶段: " + inline(LOCAL_STAGES),
             "", "状态：", "",
             "- 全部状态: " + inline(STATUSES),
             "- 视为完成: " + inline(DONE_STATUSES),
             "",
             *_table(["退出码", "含义"], [
                 (EXIT_OK, "成功"),
                 (EXIT_FAILED, "失败/被阻断"),
                 (EXIT_UNFINISHED, "仍有作业在跑（waiting 超时）"),
             ])]
    return lines


def render() -> str:
    from smj import __version__

    lines = [
        "# smj 参考表（机器生成）",
        "",
        "> 本文件由 `python scripts/gen_docs.py` 生成，**不要手改**。",
        "> CI 用 `python scripts/gen_docs.py --check` 校验与代码一致。",
        "> 流程、物理口径与踩坑见 [smj-计算流程梳理.md](smj-计算流程梳理.md)。",
        "",
        "## 0. 版本",
        "",
        "- 包版本：`%s`" % __version__,
        "",
    ]
    lines.extend(render_cli())
    lines.append("")
    lines.extend(render_defaults())
    lines.append("")
    lines.extend(render_stages())
    lines.append("")
    lines.extend(render_criteria())
    lines.append("")
    lines.extend(render_states())
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="只校验 docs/reference.md 是否与代码一致")
    args = parser.parse_args(argv)

    expected = render()
    if args.check:
        actual = OUT.read_text(encoding="utf-8") if OUT.is_file() else ""
        if actual == expected:
            print("docs/reference.md 与代码一致")
            return 0
        print("docs/reference.md 已过期：运行 python scripts/gen_docs.py 重新生成",
              file=sys.stderr)
        # 给出第一处差异，便于定位是哪一节漂了
        old = actual.splitlines()
        new = expected.splitlines()
        for index, (got, want) in enumerate(zip(old, new), start=1):
            if got != want:
                print("第一处差异（第 %d 行）：\n  文档: %s\n  代码: %s"
                      % (index, got, want), file=sys.stderr)
                break
        else:
            print("差异在文件末尾：文档 %d 行，代码 %d 行" % (len(old), len(new)),
                  file=sys.stderr)
        return 1

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(expected)
    print("已写出 %s（%d 行）" % (OUT.relative_to(ROOT), len(expected.splitlines())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
