"""FHI-aims marker 兼容性守卫（2026-12-09, m02283 ④）。

A 链 fail-closed 依赖 aims.out 的三句英文 marker；换 FHI-aims 版本后措辞若变化，
会从"误杀"变成"静默漏判"。results 里必须记版本，版本不在已验证白名单时给
warning；这里用两个最小日志 fixture 做回归（221103 已验证，240507 未验证）。
"""
from __future__ import annotations

from pathlib import Path

from smj import provenance
from smj.stages._aims_log import relax_status

DATA = Path(__file__).resolve().parent / "data" / "aims_logs"


def test_known_version_has_no_warning():
    software = provenance.parse_aims_versions(
        (DATA / "aims-221103.out").read_text(encoding="utf-8"))
    assert software["version"] == "221103"
    assert software["program"] == "FHI-aims"
    assert provenance.aims_version_warning(software) is None


def test_unknown_version_warns():
    software = provenance.parse_aims_versions(
        (DATA / "aims-240507.out").read_text(encoding="utf-8"))
    assert software["version"] == "240507"
    warning = provenance.aims_version_warning(software)
    assert warning and "240507" in warning and "221103" in warning


def test_missing_version_warns_about_markers():
    warning = provenance.aims_version_warning({})
    assert warning and "未解析到 FHI-aims 版本" in warning
    assert "marker" in warning


def test_markers_parse_for_both_versions():
    for name in ("aims-221103.out", "aims-240507.out"):
        status = relax_status(DATA / name)
        assert status is not None, name
        assert status["converged"] is True, name
        assert status["terminated_normally"] is True, name
        assert status["last_marker"] == "converged", name


def test_known_versions_locked_to_regressed_set():
    # 新增已验证版本必须在这里加一项，并说明回归依据；测试防手滑。
    assert set(provenance.KNOWN_AIMS_VERSIONS) == {"221103"}
