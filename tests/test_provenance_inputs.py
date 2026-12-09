"""输入哈希缺口必须可见（2026-12-09, m02283 ③）。

旧 ``hash_stage_inputs`` 对缺失/超限/不可读输入静默 continue，``inputs_sha256``
看起来"全都核过"；现在把 ``{name,size,reason}`` 追加进调用方给的 ``missing``，
由 runner 写进 ``state.json`` 的 ``inputs_hash_missing`` 并在报告 0. 概览里显示。
"""
from __future__ import annotations

import pytest

from smj import config as smj_config
from smj import provenance


def test_hash_stage_inputs_records_oversize_and_missing(workdir):
    good = workdir / "geometry.in"
    good.write_text("atom 0 0 0 Au\n", encoding="utf-8")
    big = workdir / "mos.aims"
    big.write_bytes(b"x" * 2048)
    missing: list[dict] = []

    digests = provenance.hash_stage_inputs(
        [good, big, workdir / "absent.dat"], max_bytes=1024, missing=missing)

    assert list(digests) == ["geometry.in"]
    reasons = {(entry["name"], entry["reason"]) for entry in missing}
    assert ("mos.aims", "oversize") in reasons
    assert ("absent.dat", "missing") in reasons
    for entry in missing:
        assert set(entry) == {"name", "size", "reason"}
    assert next(e for e in missing if e["name"] == "mos.aims")["size"] == 2048


def test_hash_stage_inputs_unreadable_does_not_raise(workdir, monkeypatch):
    file = workdir / "control.in"
    file.write_text("x\n", encoding="utf-8")
    missing: list[dict] = []

    def boom(path, *, max_bytes=provenance.MAX_HASH_BYTES):
        return None

    monkeypatch.setattr(provenance, "sha256_file", boom)
    digests = provenance.hash_stage_inputs([file], missing=missing)
    assert digests == {}
    assert missing and missing[0]["name"] == "control.in"
    assert missing[0]["reason"] == "unreadable"


def test_hash_stage_outputs_records_missing(workdir):
    stage = workdir / "stage"
    stage.mkdir()
    (stage / "aims.out").write_text("ok\n", encoding="utf-8")
    missing: list[str] = []
    digests = provenance.hash_stage_outputs(stage, ["aims.out", "geometry.in.next_step"],
                                            missing=missing)
    assert set(digests) == {"aims.out"}
    assert missing == ["geometry.in.next_step"]


def test_config_parses_provenance_section(workdir):
    cfg = workdir / "smj.yaml"
    cfg.write_text(
        "run:\n  name: demo\n  mode: dry-run\n"
        "provenance:\n  max_hash_bytes: 2097152\n",
        encoding="utf-8")
    loaded = smj_config.load_config(cfg)
    assert loaded.provenance.max_hash_bytes == 2097152


def test_provenance_section_too_small_rejected(workdir):
    cfg = workdir / "smj.yaml"
    cfg.write_text(
        "run:\n  name: demo\n  mode: dry-run\n"
        "provenance:\n  max_hash_bytes: 1024\n",
        encoding="utf-8")
    with pytest.raises(smj_config.ConfigError):
        smj_config.load_config(cfg)
