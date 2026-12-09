"""SIESTA 5.4.2 日志/清单解析的边界。

`smj.siesta.io` 是 B 链唯一的"文本入口"：SCF 收敛、开体系电荷、Mulliken 布居、
弛豫后 XV 几何、sha256 回取清单全在这里判。这些函数一旦"宽松放过"，错误会
一路传到力/透射/判定，所以这里专测**残缺输入必须 StageError**。
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pytest

from smj.errors import StageError
from smj.siesta.io import (
    BOHR,
    VERSION,
    convergence,
    mulliken_populations,
    open_charge,
    relaxed_geometry,
)
from smj.siesta.stages import _sha_manifest

LOG_HEAD = "Version         : %s\n" % VERSION
END = ">> End of run:   10-JAN-2025\n"
CYCLE = "SCF cycle converged after 1 iterations\n"


def _good_log(**extra_lines) -> str:
    body = "scf: 1 0 0 0 0 -3.40 0\n" + CYCLE
    return LOG_HEAD + body + END


# --------------------------------------------------------------------------- #
# convergence
# --------------------------------------------------------------------------- #
def test_convergence_accepts_clean_run_and_last_iteration():
    log = (LOG_HEAD
           + "scf: 3 0 0 0 0 -3.41 0\n" + CYCLE
           + "scf: 7 0 0 0 0 -3.42 0\n" + CYCLE
           + END)
    result = convergence(log)
    assert result["version"] == VERSION
    assert result["scf_converged"] is True
    assert result["scf_iterations"] == 7
    assert result["final_moment_muB"] is None


def test_convergence_reads_last_spin_moment():
    log = (LOG_HEAD
           + "scf: 1 0 0 0 0 -3.40 0\n" + CYCLE
           + "spin moment: {  1.500000 }   2.000000\n"
           + END)
    assert convergence(log)["final_moment_muB"] == pytest.approx(2.0)


@pytest.mark.parametrize("wrong", ["5.4.1", "5.6.0"])
def test_convergence_rejects_other_siesta_versions(wrong):
    log = LOG_HEAD.replace(VERSION, wrong) + "scf: 1 0 0 0 0 -3.40 0\n" + CYCLE + END
    with pytest.raises(StageError, match="expected SIESTA"):
        convergence(log)


def test_convergence_rejects_missing_end_of_run():
    with pytest.raises(StageError, match="End of run"):
        convergence(_good_log().replace(END, ""))


@pytest.mark.parametrize("marker", [
    "SCF_NOT_CONV", "GEOM_NOT_CONV", "OUT_OF_TIME", "FATAL: something broke"])
def test_convergence_rejects_failure_markers(marker):
    with pytest.raises(StageError, match="failure or nonconvergence"):
        convergence(_good_log() + marker + "\n")


def test_convergence_rejects_missing_iteration():
    with pytest.raises(StageError, match="missing scf iteration"):
        convergence(LOG_HEAD + CYCLE + END)


def test_convergence_rejects_final_cycle_without_convergence_line():
    with pytest.raises(StageError, match="final cycle did not converge"):
        convergence(LOG_HEAD + "scf: 1 0 0 0 0 -3.40 0\n" + END)


def test_convergence_requires_ts_scf_iterations_for_open_systems():
    log = _good_log()
    with pytest.raises(StageError, match="missing ts-scf iteration"):
        convergence(log, open_system=True)


# --------------------------------------------------------------------------- #
# open_charge
# --------------------------------------------------------------------------- #
def test_open_charge_rejects_wrong_field_count():
    two = ("transiesta: Charge distribution, target = 10.0\n"
           "Total charge [Q] : 5.51 10.01\n")
    with pytest.raises(StageError, match="invalid spin-resolved"):
        open_charge(two, "collinear")
    three = two.replace("5.51 10.01", "5.51 4.5 10.01")
    with pytest.raises(StageError, match="invalid spin-resolved"):
        open_charge(three, "unpolarized")


def test_open_charge_rejects_missing_distribution():
    with pytest.raises(StageError, match="missing final charge distribution"):
        open_charge("nothing here\n", "collinear")


# --------------------------------------------------------------------------- #
# mulliken_populations
# --------------------------------------------------------------------------- #
def _table(rows: str, *, terminator: bool = True) -> str:
    text = ("Mulliken Atomic Populations:\n"
            "Atom #   charge [q] valence [e]  Species\n" + rows + "\n")
    if terminator:
        text += "--------------------\n Total     0.000000\n"
    return text


def test_mulliken_parses_rows_with_one_based_index():
    log = _table("     1     0.100000     1.900000  Au\n"
                 "     2    -0.200000     0.800000  S")
    assert mulliken_populations(log) == [
        (1, 0.1, 1.9, "Au"), (2, -0.2, 0.8, "S")]


def test_mulliken_uses_last_complete_table():
    first = _table("     1     1.000000     1.000000  Au")
    second = _table("     1     0.500000     1.500000  Au")
    assert mulliken_populations(first + second) == [(1, 0.5, 1.5, "Au")]


def test_mulliken_rejects_table_without_terminator():
    truncated = ("Mulliken Atomic Populations:\n"
                 "Atom #   charge [q] valence [e]  Species\n"
                 "     1     0.100000     1.900000  Au\n")
    with pytest.raises(StageError, match="missing a complete Mulliken"):
        mulliken_populations(truncated)


def test_mulliken_skips_garbage_rows_inside_block():
    log = _table("     1     0.100000     1.900000  Au\n"
                 "     oops not a row\n"
                 "     2    -0.200000     0.800000  S")
    assert [row[0] for row in mulliken_populations(log)] == [1, 2]


# --------------------------------------------------------------------------- #
# relaxed_geometry
# --------------------------------------------------------------------------- #
def _xv(elements, cell_ang, positions_ang, *, ids=None, zs=None,
        extra_count: int = 0) -> str:
    """按 SIESTA XV 的 Bohr 口径写：入参是 Å，落盘前除以 BOHR。"""
    lines = [" ".join("%.10f" % v for v in np.asarray(row) / BOHR)
             for row in np.asarray(cell_ang)]
    lines.append(" %d" % (len(elements) + extra_count))
    labels = sorted(set(elements))
    from smj.checks import ATOMIC_NUMBERS
    for i, element in enumerate(elements):
        sid = ids[i] if ids else labels.index(element) + 1
        z = zs[i] if zs else ATOMIC_NUMBERS[element]
        x, y, zz = (np.asarray(positions_ang[i], dtype=float) / BOHR)
        lines.append("%d %d %.10f %.10f %.10f" % (sid, z, x, y, zz))
    return "\n".join(lines) + "\n"


def _expected(elements, positions):
    return {"cell": np.eye(3).tolist(),
            "elements": list(elements),
            "positions": [list(p) for p in positions]}


def test_relaxed_geometry_round_trips_xyz_in_angstrom(workdir):
    elements = ["Au", "S"]
    positions = [[0.0, 0.0, 0.0], [2.4, 0.0, 0.0]]
    path = workdir / "device.XV"
    path.write_text(_xv(elements, np.eye(3), positions),
                    encoding="ascii")
    atoms, cell = relaxed_geometry(path, _expected(elements, positions))
    assert [a.element for a in atoms] == elements
    assert atoms[1].x == pytest.approx(2.4, abs=1e-6)
    assert np.asarray(cell) == pytest.approx(np.eye(3))


def test_relaxed_geometry_rejects_atom_count_mismatch(workdir):
    elements = ["Au", "S"]
    path = workdir / "device.XV"
    path.write_text(_xv(elements, np.eye(3), [[0, 0, 0], [1.2, 0, 0]],
                        extra_count=1), encoding="ascii")
    with pytest.raises(StageError, match="XV atom count"):
        relaxed_geometry(path, _expected(elements, [[0, 0, 0], [1.2, 0, 0]]))


def test_relaxed_geometry_rejects_cell_change(workdir):
    elements = ["Au"]
    path = workdir / "device.XV"
    bigger = np.eye(3) * 1.01
    path.write_text(_xv(elements, bigger, [[0, 0, 0]]), encoding="ascii")
    with pytest.raises(StageError, match="XV cell changed"):
        relaxed_geometry(path, _expected(elements, [[0, 0, 0]]))


def test_relaxed_geometry_rejects_wrong_species_order(workdir):
    elements = ["Au", "S"]
    path = workdir / "device.XV"
    path.write_text(_xv(elements, np.eye(3), [[0, 0, 0], [1.2, 0, 0]],
                        zs=[16, 79]), encoding="ascii")
    with pytest.raises(StageError, match="XV atom ordering"):
        relaxed_geometry(path, _expected(elements, [[0, 0, 0], [1.2, 0, 0]]))


def test_relaxed_geometry_rejects_nonfinite_coordinates(workdir):
    elements = ["Au"]
    path = workdir / "device.XV"
    path.write_text(_xv(elements, np.eye(3), [[float("nan"), 0, 0]]),
                    encoding="ascii")
    with pytest.raises(StageError, match="XV coordinates"):
        relaxed_geometry(path, _expected(elements, [[0, 0, 0]]))


# --------------------------------------------------------------------------- #
# _sha_manifest（stages.py 的 input.sha256 / output.sha256 解析）
# --------------------------------------------------------------------------- #
def _sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _manifest(workdir: Path, records: list[tuple[str, str]], *, name: str = "x") -> Path:
    path = workdir / (name + ".sha256")
    lines = []
    for filename, digest in records:
        body = "" if digest is None else digest
        lines.append("%s  %s" % (body, filename))
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


def test_sha_manifest_accepts_matching_files(workdir):
    (workdir / "a.txt").write_text("alpha", encoding="utf-8")
    (workdir / "b.txt").write_text("beta", encoding="utf-8")
    path = _manifest(workdir, [("a.txt", _sha("alpha")), ("b.txt", _sha("beta"))])
    data = _sha_manifest(path, ["a.txt", "b.txt"])
    assert data == {"a.txt": _sha("alpha"), "b.txt": _sha("beta")}


def test_sha_manifest_rejects_duplicate_record(workdir):
    (workdir / "a.txt").write_text("alpha", encoding="utf-8")
    digest = _sha("alpha")
    path = _manifest(workdir, [("a.txt", digest), ("a.txt", digest)])
    with pytest.raises(StageError):
        _sha_manifest(path, ["a.txt"])


def test_sha_manifest_rejects_missing_or_extra_records(workdir):
    (workdir / "a.txt").write_text("alpha", encoding="utf-8")
    (workdir / "b.txt").write_text("beta", encoding="utf-8")
    only_a = _manifest(workdir, [("a.txt", _sha("alpha"))])
    with pytest.raises(StageError):
        _sha_manifest(only_a, ["a.txt", "b.txt"])
    both = _manifest(workdir, [("a.txt", _sha("alpha")), ("b.txt", _sha("beta"))],
                     name="both")
    with pytest.raises(StageError):
        _sha_manifest(both, ["a.txt"])


def test_sha_manifest_rejects_changed_file(workdir):
    (workdir / "a.txt").write_text("alpha", encoding="utf-8")
    path = _manifest(workdir, [("a.txt", _sha("alpha"))])
    (workdir / "a.txt").write_text("ALPHA", encoding="utf-8")
    with pytest.raises(StageError, match="missing or changed file"):
        _sha_manifest(path, ["a.txt"])


def test_sha_manifest_rejects_path_like_names(workdir):
    (workdir / "a.txt").write_text("alpha", encoding="utf-8")
    path = workdir / "escape.sha256"
    path.write_text("%s  ../a.txt\n" % _sha("alpha"), encoding="ascii")
    with pytest.raises(StageError):
        _sha_manifest(path, ["../a.txt"])

