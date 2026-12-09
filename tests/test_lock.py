"""run 级锁：跨 fd/线程竞争、超时、重入，以及 CLI 接线。

宿主 ``workdir`` 夹具见 ``tests/conftest.py``（本机 tmp_path 不可写）。
"""
from __future__ import annotations

import os
import threading
import time
from contextlib import contextmanager
from pathlib import Path

import pytest

from smj.lock import (LOCK_NAME, RunLockedError, _platform_lock, holder_text,
                      lock_path, run_lock)


def _config_yaml(workdir: Path) -> Path:
    run = workdir / "run"
    run.mkdir()
    xyz = workdir / "mol.xyz"
    xyz.write_text("2\nprobe\nS 0.0 0.0 -1.0\nS 0.0 0.0 1.0\n", encoding="utf-8")
    cfg = workdir / "smj.yaml"
    cfg.write_text(
        "run:\n  name: probe\n  dir: %s\n  mode: dry-run\n"
        "molecule:\n  xyz: %s\n"
        % (run.resolve().as_posix(), xyz.resolve().as_posix()),
        encoding="utf-8")
    return cfg


def test_lock_file_is_created_and_stamped(workdir):
    with run_lock(workdir) as path:
        assert path == workdir / LOCK_NAME
        assert path.is_file()
        # 锁定期内只能读 payload 区（第 0 字节被锁），holder_text 走该偏移。
        assert "pid=%d" % os.getpid() in holder_text(path)
    assert lock_path(workdir).is_file()  # 刻意不删：删正在被锁的文件会破坏互斥


def test_reentrant_within_same_thread(workdir):
    with run_lock(workdir):
        with run_lock(workdir):
            with run_lock(workdir):
                pass
        # 内层退出后外层仍持有锁
        with run_lock(workdir):
            pass
    with run_lock(workdir):  # 全部释放后可以重新拿
        pass


def test_second_os_handle_cannot_take_the_lock(workdir):
    with run_lock(workdir):
        fd = os.open(str(lock_path(workdir)), os.O_RDWR)
        try:
            with pytest.raises(OSError):
                _platform_lock(fd)
        finally:
            os.close(fd)


def test_contention_from_another_thread_reports_holder(workdir):
    started = threading.Event()
    release = threading.Event()

    def holder() -> None:
        with run_lock(workdir):
            started.set()
            release.wait(10)

    thread = threading.Thread(target=holder, daemon=True)
    thread.start()
    try:
        assert started.wait(10), "持有线程没有拿到锁"
        with pytest.raises(RunLockedError) as excinfo:
            with run_lock(workdir, timeout=0.2):
                pass
        message = str(excinfo.value)
        assert "另一个 smj 进程" in message
        assert "pid=%d" % os.getpid() in message
    finally:
        release.set()
        thread.join(10)
    assert not thread.is_alive()
    with run_lock(workdir):  # 释放后立即可用
        pass


def test_infinite_timeout_waits_until_release(workdir):
    started = threading.Event()

    def holder() -> None:
        with run_lock(workdir):
            started.set()
            time.sleep(0.4)

    thread = threading.Thread(target=holder, daemon=True)
    thread.start()
    try:
        assert started.wait(10)
        began = time.monotonic()
        with run_lock(workdir, timeout=None):
            waited = time.monotonic() - began
        assert waited >= 0.2
    finally:
        thread.join(10)


def test_stale_lock_file_does_not_block(workdir):
    lock_path(workdir).write_text("pid=999999 time=2000-01-01T00:00:00\n", encoding="utf-8")
    with run_lock(workdir):
        pass


def test_cli_stage_takes_run_lock(monkeypatch, workdir):
    import smj.cli as cli

    cfg = _config_yaml(workdir)
    seen: list[Path] = []

    @contextmanager
    def fake_lock(run_dir, *, timeout=0.0):
        seen.append(Path(run_dir))
        yield Path(run_dir) / LOCK_NAME

    class FakeRunner:
        def run(self, start, end, keep_going=None, force=False):
            return []

    monkeypatch.setattr(cli, "run_lock", fake_lock)
    # 用 run 命令验证接线；替换 runner 以免依赖 FHI-aims 二进制/species。
    monkeypatch.setattr(cli, "_make_runner", lambda args, config: FakeRunner())
    assert cli.main(["run", "--dry-run", "-c", str(cfg)]) == 0
    assert seen == [workdir.resolve() / "run" / "probe"]


def test_cli_lock_contention_is_a_clean_error(monkeypatch, capsys, workdir):
    import smj.cli as cli

    cfg = _config_yaml(workdir)

    @contextmanager
    def busy_lock(run_dir, *, timeout=0.0):
        raise RunLockedError("另一个 smj 进程正在操作同一个 run（%s）" % run_dir)
        yield  # pragma: no cover - 仅为生成器语义

    monkeypatch.setattr(cli, "run_lock", busy_lock)
    assert cli.main(["stage", "molecule_opt", "--prepare", "--dry-run", "-c", str(cfg)]) == 1
    _out, err = capsys.readouterr()
    assert "另一个 smj 进程正在操作同一个 run" in err
    assert "Traceback" not in err
