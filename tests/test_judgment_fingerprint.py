"""判定指纹必须对"会改变判定结果"的源码敏感（2026-12-09, m02283 ①）。

旧实现只哈希 verdict.py + junction/criteria.py + junction/validate.py；
landauer.py 的积分公式、checks.py 的几何阈值、siesta/report.py 的 B 链
physics_verdict 改动后，旧 manifest 不会被判过期。这里用 monkeypatch
``_read_bytes`` 给 landauer.py 追加一个字节，证明指纹会变。
"""
from __future__ import annotations

from smj import verdict


def test_landauer_single_byte_change_alters_fingerprint(monkeypatch):
    verdict.judgment_fingerprint.cache_clear()
    baseline = verdict.judgment_fingerprint()
    target = next(path for path in verdict.judgment_sources()
                  if path.name == "landauer.py")
    original = verdict._read_bytes

    def patched(path):
        data = original(path)
        if path == target:
            return data + b"\n# fingerprint sensitivity probe (m02283)\n"
        return data

    monkeypatch.setattr(verdict, "_read_bytes", patched)
    verdict.judgment_fingerprint.cache_clear()
    changed = verdict.judgment_fingerprint()
    verdict.judgment_fingerprint.cache_clear()
    assert changed != baseline


def test_criteria_change_alters_fingerprint(monkeypatch):
    verdict.judgment_fingerprint.cache_clear()
    baseline = verdict.judgment_fingerprint()
    target = next(path for path in verdict.judgment_sources()
                  if path.name == "criteria.py")
    original = verdict._read_bytes
    monkeypatch.setattr(
        verdict, "_read_bytes",
        lambda path: (original(path) + b"\n# changed\n") if path == target else original(path))
    verdict.judgment_fingerprint.cache_clear()
    assert verdict.judgment_fingerprint() != baseline
    verdict.judgment_fingerprint.cache_clear()


def test_unreadable_source_does_not_raise(monkeypatch):
    verdict.judgment_fingerprint.cache_clear()
    original = verdict._read_bytes

    def broken(path):
        if path.name == "checks.py":
            raise OSError("simulated unreadable")
        return original(path)

    monkeypatch.setattr(verdict, "_read_bytes", broken)
    verdict.judgment_fingerprint.cache_clear()
    value = verdict.judgment_fingerprint()
    assert len(value) == 64
    verdict.judgment_fingerprint.cache_clear()
