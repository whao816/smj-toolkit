"""测试公共夹具。

本机 %TEMP% 处在 DSH 沙箱的写限制之外（在 ``%TEMP%\\dsh-*`` 下 mkdir 报
``WinError 5``），pytest 自带的 ``tmp_path`` 会因此在 ``tmp_path_factory.mktemp``
处失败，且它建的 basetemp 目录事后连 ``Get-Acl`` 都无权访问、删不掉。
所以所有测试统一用仓库内 ``.tmp/`` 下自建自删的 ``workdir``（已在 .gitignore）。
"""
from __future__ import annotations

import os
import shutil
import subprocess
import uuid
from pathlib import Path
from typing import Iterator

import pytest


@pytest.fixture()
def workdir() -> Iterator[Path]:
    # 与 pytest 的 tmp_path 语义保持一致：给绝对路径。代码里普遍把配置里的
    # 相对路径按 run 目录解析，相对 workdir 会让 ``root / source`` 二次拼接。
    base = (Path(".tmp") / ("t-" + uuid.uuid4().hex[:8])).resolve()
    base.mkdir(parents=True)
    try:
        yield base
    finally:
        shutil.rmtree(base, ignore_errors=True)


def usable_bash() -> str | None:
    """返回真正能跑命令的 bash 路径，否则 None。

    Windows 上 ``shutil.which("bash")`` 能找到 Git bash，但在本机 DSH 沙箱里
    它一启动就报 ``couldn't create signal pipe, Win32 error 5``（沙箱禁止
    命名管道）。只检查"文件存在"会把这些测试判成失败，所以这里先跑一条
    无害命令探活。
    """
    bash = shutil.which("bash")
    if os.name == "nt":
        git = shutil.which("git")
        if git:
            bundled = Path(git).parents[1] / "bin" / "bash.exe"
            if bundled.is_file():
                bash = str(bundled)
    if not bash:
        return None
    try:
        probe = subprocess.run([bash, "-c", "exit 0"], capture_output=True,
                               timeout=20)
    except (OSError, subprocess.SubprocessError):
        return None
    return bash if probe.returncode == 0 else None


@pytest.fixture()
def bash_exe() -> str:
    path = usable_bash()
    if path is None:
        pytest.skip("需要可执行的 bash（本机沙箱禁止 Git bash 创建信号管道）")
    return path
