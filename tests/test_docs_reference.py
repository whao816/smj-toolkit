"""``docs/reference.md`` 必须与代码同步（与 CI docs job 等价的本地闸门）。

参考表由 ``scripts/gen_docs.py`` 从 CLI 解析器、配置 dataclass、阶段注册表与
判据注册表生成。改了这些契约却忘记重新生成时，这条测试会点名，而不是让文档
悄悄过期。
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load_gen_docs():
    path = ROOT / "scripts" / "gen_docs.py"
    spec = importlib.util.spec_from_file_location("smj_gen_docs", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_required_flag_is_not_version_dependent():
    # 位置参数 nargs="*" 在 Python 3.10/3.11 会被 argparse 标成 required=True，
    # 3.12 起才是 False；生成器必须按 nargs 语义判，否则文档随解释器版本漂移。
    gen = _load_gen_docs()
    star = argparse.Action(option_strings=[], dest="inputs", nargs="*")
    star.required = True                     # 3.10/3.11 的 argparse 就是这样标的
    assert gen._required(star) is False
    assert gen._required(argparse.Action(option_strings=[], dest="stage")) is True
    assert gen._required(argparse.Action(option_strings=["-o"], dest="out", required=True)) is True
    assert gen._required(argparse.Action(option_strings=["-o"], dest="out")) is False


def test_reference_md_matches_code():
    gen = _load_gen_docs()
    expected = gen.render()
    actual = (ROOT / "docs" / "reference.md").read_text(encoding="utf-8")
    if actual != expected:
        exp_lines = expected.splitlines()
        got_lines = actual.splitlines()
        for number, (want, got) in enumerate(zip(exp_lines, got_lines), start=1):
            if want != got:
                raise AssertionError(
                    "docs/reference.md 第 %d 行与代码不一致：\n  文件: %r\n  预期: %r\n"
                    "跑 `python scripts/gen_docs.py` 重新生成（并检查改动是否该进 CHANGELOG）。"
                    % (number, got, want)
                )
        raise AssertionError(
            "docs/reference.md 行数 %d 与代码生成的 %d 不一致；跑 "
            "`python scripts/gen_docs.py` 重新生成。"
            % (len(got_lines), len(exp_lines))
        )
