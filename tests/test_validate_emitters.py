"""判据发射器落地（2026-12-09, m02283 ②）：scf_converged / electrodes_disjoint / au_s_bond。"""
from __future__ import annotations

from smj.junction.geometry import Atom, write_aims_geometry
from smj.junction.validate import validate_junction_geometry, validate_junction_run


def _check(report, name):
    return next(c for c in report["checks"] if c["name"] == name)


def test_scf_converged_ok(workdir):
    (workdir / "aims.out").write_text(
        "FHI-aims version      : 221103\nSelf-consistency cycle converged.\n"
        "Present geometry is converged.\nHave a nice day.\n", encoding="utf-8")
    check = _check(validate_junction_run(workdir), "scf_converged")
    assert check["passed"] is True


def test_scf_converged_error(workdir):
    (workdir / "aims.out").write_text(
        "FHI-aims version      : 221103\nSCF is not yet converged\n", encoding="utf-8")
    check = _check(validate_junction_run(workdir), "scf_converged")
    assert check["passed"] is False
    assert check["severity"] == "error"


def test_scf_converged_not_applicable_without_aims(workdir):
    check = _check(validate_junction_run(workdir), "scf_converged")
    assert check["applicable"] is False


def _geometry(workdir, *, au_s: float, left_elec, right_elec):
    atoms = [
        Atom("S", 0.0, 0.0, 0.0),
        Atom("C", 1.80, 0.0, 0.0),
        Atom("Au", 0.0, 0.0, au_s),
        Atom("Au", -5.0, 0.0, 0.0),
        Atom("Au", 5.0, 0.0, 0.0),
    ]
    geo = workdir / "geometry.in"
    write_aims_geometry(geo, atoms)
    metadata = {
        "left_surface_indices": [4],
        "right_surface_indices": [5],
        "left_electrode_indices": left_elec,
        "right_electrode_indices": right_elec,
        "left_linker_index": 1,
        "right_linker_index": 1,
        "left_tip_index": 3,
        "right_tip_index": 3,
    }
    return validate_junction_geometry(workdir, metadata=metadata, geometry=geo)


def test_electrodes_disjoint_ok(workdir):
    check = _check(_geometry(workdir, au_s=2.42, left_elec=[4], right_elec=[5]),
                   "electrodes_disjoint")
    assert check["passed"] is True


def test_electrodes_disjoint_error_on_shared_atoms(workdir):
    check = _check(_geometry(workdir, au_s=2.42, left_elec=[4], right_elec=[4, 5]),
                   "electrodes_disjoint")
    assert check["passed"] is False
    assert check["severity"] == "error"
    assert check["value"] == [4]


def test_au_s_bond_inside_band(workdir):
    check = _check(_geometry(workdir, au_s=2.42, left_elec=[4], right_elec=[5]),
                   "au_s_bond")
    assert check["passed"] is True
    assert check["value"] == 2.42


def test_au_s_bond_outside_band_warns(workdir):
    check = _check(_geometry(workdir, au_s=2.68, left_elec=[4], right_elec=[5]),
                   "au_s_bond")
    assert check["passed"] is False
    assert check["severity"] == "warn"


def test_au_s_bond_not_applicable_for_thioether(workdir):
    atoms = [
        Atom("S", 0.0, 0.0, 0.0),
        Atom("C", 1.80, 0.0, 0.0),
        Atom("C", -1.80, 0.0, 0.0),
        Atom("Au", 0.0, 0.0, 2.68),
        Atom("Au", -5.0, 0.0, 0.0),
        Atom("Au", 5.0, 0.0, 0.0),
    ]
    geo = workdir / "geometry.in"
    write_aims_geometry(geo, atoms)
    metadata = {
        "left_surface_indices": [5], "right_surface_indices": [6],
        "left_electrode_indices": [5], "right_electrode_indices": [6],
        "left_linker_index": 1, "right_linker_index": 1,
        "left_tip_index": 4, "right_tip_index": 4,
    }
    report = validate_junction_geometry(workdir, metadata=metadata, geometry=geo)
    check = _check(report, "au_s_bond")
    assert check["applicable"] is False

def test_coverage_separates_gate_checked_from_manual() -> None:
    from smj.report import _criteria_coverage

    cov = _criteria_coverage([])
    assert cov["manual"] == ["grid_independence"]
    assert cov["gate_checked"] == ["electrodes_disjoint"]
    assert "electrodes_disjoint" not in cov["not_emitted"]
    assert len(cov["rows"]) == 24


def test_truncated_aims_log_is_not_a_converged_scf(workdir):
    """故障注入回归：只有 'Present geometry is converged.'、缺正常结束标记的日志。"""
    (workdir / "aims.out").write_text(
        "FHI-aims version      : 221103\nPresent geometry is converged.\n",
        encoding="utf-8")
    check = _check(validate_junction_run(workdir), "aims_scf")
    assert check["passed"] is False
    assert check["severity"] == "error"
    assert "Have a nice day." in check["detail"]


def test_out_of_range_surface_index_reports_error_instead_of_crashing(workdir):
    """故障注入回归：metadata 表面索引越界不得抛 IndexError。"""
    atoms = [Atom("Au", 0.0, 0.0, 0.0), Atom("Au", 1.0, 0.0, 0.0),
             Atom("S", 2.0, 0.0, 0.0)]
    geo = workdir / "geometry.in"
    write_aims_geometry(geo, atoms)
    report = validate_junction_geometry(workdir, geometry=geo, metadata={
        "left_surface_indices": [9], "right_surface_indices": [2],
        "left_electrode_indices": [1, 2], "right_electrode_indices": [2, 3],
        "left_linker_index": 3, "right_linker_index": 3,
        "left_tip_index": 3, "right_tip_index": 3,
    })
    assert any(c["severity"] == "error" for c in report["checks"])
    assert _check(report, "junction_geom_surface_valid")["passed"] is False
