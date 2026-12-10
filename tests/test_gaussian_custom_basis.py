"""Gaussian 自定义混合基组（genecp）与路由附加关键字。

2026-12-01 p-Ben-CuII：Cu 用 LANL08 赝势、其余 6-31+G(d)，并与 D3(BJ) 对照。
Gaussian 的 gen/genecp 块**不接受基组名**（实测 G16 C.02 在 L301 报
"End of file reading basis center"），所以必须把 BSE 的显式卡片写进输入；
LANL08 也不是本安装的内置路由基组名。这里锁住输入写出器的三个新开关。
"""
from __future__ import annotations

import re
from pathlib import Path
from types import SimpleNamespace

import pytest

from smj.config import MoleculeConfig
from smj.engines.gaussian import GaussianEngine
from smj.errors import StageError
from smj.junction.inputs import make_gaussian_input

_XYZ = "2\nm\nC 0.0 0.0 0.0\nH 1.09 0.0 0.0\n"
_BLOCK = "C 0\nS 1 1.00\n  1.0 1.0\n****\nCu 0\nS 1 1.00\n  1.0 1.0\n****\n\nCU 0\nCU-ECP 2 10\n"


def _env() -> dict:
    return {"nproc": 4, "partition": "debug", "g16root": "/opt/g16",
            "g16_mem": "16G", "g16_walltime": "01:00:00"}


def _write_xyz(workdir: Path) -> Path:
    xyz = workdir / "m.xyz"
    xyz.write_text(_XYZ, encoding="utf-8")
    return xyz


def _route(gjf: Path) -> str:
    return [line for line in gjf.read_text(encoding="utf-8").splitlines()
            if line.startswith("#")][0]


def test_freq_off_removes_freq_keyword(workdir: Path):
    out = workdir / "out"
    out.mkdir()
    make_gaussian_input(_write_xyz(workdir), out, "mol", env=_env(), freq=False)
    route = _route(out / "mol.gjf")
    assert "opt" in route
    assert not re.search(r"\bfreq\b", route)


def test_route_extra_is_appended(workdir: Path):
    out = workdir / "out"
    out.mkdir()
    make_gaussian_input(_write_xyz(workdir), out, "mol", env=_env(),
                        basis="genecp", basis_block=_BLOCK,
                        route_extra="empiricaldispersion=gd3bj")
    route = _route(out / "mol.gjf")
    assert "empiricaldispersion=gd3bj" in route
    assert "opt freq" in route


def test_basis_block_written_after_coordinates(workdir: Path):
    out = workdir / "out"
    out.mkdir()
    make_gaussian_input(_write_xyz(workdir), out, "mol", env=_env(),
                        basis="genecp", basis_block=_BLOCK)
    text = (out / "mol.gjf").read_text(encoding="utf-8")
    coords_end = text.index("1.09000000")
    block_start = text.index("C 0\nS 1 1.00")
    assert coords_end < block_start
    # 坐标与基组卡片之间必须恰好留一个空行（Gaussian 用空行结束几何段）。
    assert "\n\nC 0\n" in text
    assert "CU-ECP 2 10" in text
    # ECP 段必须以空行收尾；紧跟 EOF 会让 G16 报
    # "EOF while reading ECP pointer card."（2026-12-01 实测）。
    assert text.endswith("CU-ECP 2 10\n\n")


def test_engine_prepare_reads_basis_file(workdir: Path):
    xyz = _write_xyz(workdir)
    (workdir / "genecp.txt").write_text(_BLOCK, encoding="utf-8")
    stage = workdir / "molecule_opt"
    stage.mkdir()
    molecule = MoleculeConfig(opt_engine="gaussian", method="b3lyp",
                              basis="genecp", basis_file="genecp.txt",
                              route_extra="empiricaldispersion=gd3bj")
    ctx = SimpleNamespace(config=SimpleNamespace(mode="local"),
                          log=lambda _msg: None)
    GaussianEngine().prepare(
        ctx, stage, stage="molecule_opt", molecule=molecule, xyz=xyz,
        natoms=2, electron_note="", estimate={}, env=_env())
    text = (stage / "mol.gjf").read_text(encoding="utf-8")
    assert "CU-ECP 2 10" in text
    assert "empiricaldispersion=gd3bj" in _route(stage / "mol.gjf")


def test_engine_prepare_without_block_for_genecp_raises(workdir: Path):
    xyz = _write_xyz(workdir)
    stage = workdir / "molecule_opt"
    stage.mkdir()
    molecule = MoleculeConfig(opt_engine="gaussian", basis="genecp")
    ctx = SimpleNamespace(config=SimpleNamespace(mode="local"),
                          log=lambda _msg: None)
    with pytest.raises(StageError):
        GaussianEngine().prepare(
            ctx, stage, stage="molecule_opt", molecule=molecule, xyz=xyz,
            natoms=2, electron_note="", estimate={}, env=_env())
