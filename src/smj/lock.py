"""run 级互斥锁：同一时刻只允许一个 smj 进程推进同一个 run。

为什么需要
----------
``StageRunner`` 的「查状态 → 改状态 → 提交」不是原子的：两个终端同时跑
``smj stage transiesta_scf --run`` 时，双方都会看到 ``prepared``，于是各自
``sbatch`` 一次，集群上留下两个作业、两个作业号抢同一个 stage 目录。
``state.json`` 的原子写只保证文件不截断，挡不住这种逻辑竞态。

实现
----
锁文件 ``<run>/.smj.lock``，进程间用 OS 级文件锁（POSIX ``fcntl.flock``、
Windows ``msvcrt.locking`` 字节区 [0,1)）。锁文件**不删除**：删除正在被
flock 的文件会让两个进程各持一把锁（POSIX 经典竞态），保留一个 160 字节
的 pid/时间戳文件成本可以忽略，``state.json`` 里的阶段状态才是真值。

同一进程内可重入（按线程计数），因为 CLI 里可能「先锁住 handler，再调
``StageRunner.run`` 里的多个动作」；不同线程/进程一律视为竞争。

用法::

    from smj.lock import run_lock

    with run_lock(config.run_dir):
        ...  # 查状态、提交、写状态
"""

from __future__ import annotations

import os
import threading
import time
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

from .errors import SmjError

__all__ = ["LOCK_NAME", "RunLockedError", "holder_text", "lock_path", "run_lock"]

LOCK_NAME = ".smj.lock"
_PAYLOAD_BYTES = 160
# 只锁第 0 个字节；持有者信息从第 1 字节起写，这样竞争方在锁定期也能读到
# 「谁拿着锁」（Windows 上被锁区间对其它句柄连读都会拒绝）。
_PAYLOAD_OFFSET = 1


class RunLockedError(SmjError):
    """同一个 run 已被另一个 smj 进程（或线程）锁定。"""


@dataclass
class _Handle:
    fd: int
    depth: int


_guard = threading.Lock()
_held: dict[tuple[str, int], _Handle] = {}


def lock_path(run_dir: str | Path) -> Path:
    """返回某个 run 的锁文件路径（不创建）。"""
    return Path(run_dir) / LOCK_NAME


def _platform_lock(fd: int) -> None:
    """非阻塞地取锁；拿不到时抛 ``OSError``。"""
    if os.name == "nt":  # pragma: no cover - 平台分支，CI 两平台各跑一半
        import msvcrt

        os.lseek(fd, 0, os.SEEK_SET)
        msvcrt.locking(fd, msvcrt.LK_NBLCK, 1)
    else:
        import fcntl

        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)


def _platform_unlock(fd: int) -> None:
    if os.name == "nt":  # pragma: no cover - 平台分支
        import msvcrt

        try:
            os.lseek(fd, 0, os.SEEK_SET)
            msvcrt.locking(fd, msvcrt.LK_UNLCK, 1)
        except OSError:  # 已经释放/句柄失效：由 close 兜底
            pass
    else:
        import fcntl

        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        except OSError:  # pragma: no cover - 同上
            pass


def holder_text(path: str | Path) -> str:
    """读锁文件里记录的持有者文本（锁定期内也可读；失败返回空串）。"""
    try:
        fd = os.open(str(path), os.O_RDONLY)
    except OSError:
        return ""
    try:
        os.lseek(fd, _PAYLOAD_OFFSET, os.SEEK_SET)
        data = os.read(fd, _PAYLOAD_BYTES)
    except OSError:
        return ""
    finally:
        try:
            os.close(fd)
        except OSError:  # pragma: no cover
            pass
    return data.decode("utf-8", errors="replace").strip()


def _holder(path: Path) -> str:
    """读锁文件里记录的持有者（尽力而为，失败给"未知"）。"""
    return holder_text(path) or "未知"


def _acquire(fd: int, path: Path, timeout: float | None) -> None:
    deadline = None if timeout is None else time.monotonic() + max(0.0, float(timeout))
    while True:
        try:
            _platform_lock(fd)
            return
        except OSError:
            if deadline is not None and time.monotonic() >= deadline:
                raise RunLockedError(
                    "另一个 smj 进程正在操作同一个 run（%s）。持有者：%s。"
                    "等它结束后重试；确认进程已退出后可删除锁文件（文件本身不影响下次运行）。"
                    % (path.parent, _holder(path))
                ) from None
            time.sleep(0.1)


def _stamp(fd: int) -> None:
    """把 pid/时间写进锁文件（第 1 字节起，避开被锁区间），供竞争方看到持有者。"""
    payload = ("pid=%d time=%s" % (os.getpid(), time.strftime("%Y-%m-%dT%H:%M:%S"))).encode()
    payload = payload[:_PAYLOAD_BYTES].ljust(_PAYLOAD_BYTES, b" ")
    os.lseek(fd, _PAYLOAD_OFFSET, os.SEEK_SET)
    os.write(fd, payload)
    try:
        os.ftruncate(fd, _PAYLOAD_OFFSET + _PAYLOAD_BYTES)
    except OSError:  # pragma: no cover - 文件系统不支持截断时 payload 已经是定长
        pass


@contextmanager
def run_lock(run_dir: str | Path, *, timeout: float | None = 0.0) -> Iterator[Path]:
    """锁定 ``run_dir``；``timeout=0`` 表示拿不到立刻报错，``None`` 表示一直等。

    产出锁文件路径，便于调用方记录。同一线程内可嵌套（内层不重复取锁）。
    """
    path = lock_path(run_dir)
    key = (os.path.abspath(str(path)), threading.get_ident())
    with _guard:
        handle = _held.get(key)
        if handle is not None:
            handle.depth += 1
    if handle is not None:
        try:
            yield path
        finally:
            with _guard:
                handle.depth -= 1
                if handle.depth <= 0:
                    _held.pop(key, None)
        return

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(str(path), os.O_RDWR | os.O_CREAT, 0o644)
    try:
        if os.fstat(fd).st_size < 1:  # Windows 只锁已存在的字节
            os.write(fd, b"\n")
        _acquire(fd, path, timeout)
        _stamp(fd)
    except BaseException:
        try:
            os.close(fd)
        except OSError:  # pragma: no cover - 关不掉就交给 GC
            pass
        raise

    with _guard:
        _held[key] = _Handle(fd=fd, depth=1)
    try:
        yield path
    finally:
        with _guard:
            _held.pop(key, None)
        _platform_unlock(fd)
        try:
            os.close(fd)
        except OSError:  # pragma: no cover
            pass
