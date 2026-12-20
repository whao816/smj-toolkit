"""A3 / R05–R06: thermal windows and frozen-spectrum chemical-potential grids."""
import csv
import math

import numpy as np
import pytest

from smj.analysis import shifted_moments
from smj.junction.landauer import KB_EV_PER_K
from smj.response import build_response, export, successful
from smj.siesta.io import read_json, sha
from test_response import archive
from test_response_cli import _call, _snapshot
from test_siesta_report import comparison_files  # noqa: F401


@pytest.mark.parametrize("backend", ["aitranss", "transiesta"])
def test_r05_r06_constant_frozen_grid_and_original_temperature(workdir, backend):
    grid = np.linspace(-2., 2., 4001)
    root = archive(workdir / "r", backend, energy=grid, values=np.full_like(grid, .4),
                   temperature=275., verdict="inconclusive")
    data = build_response([root], temperatures_k=[300, 250, 300], delta_mu_ev=[.1, 0., -.1, .1])
    source, = data["sources"]
    assert source["temperature_K"] == 275. and source["original_verdict"] == "inconclusive"
    assert [(r["temperature_K"], r["delta_mu_eV"]) for r in data["rows"]] == [
        (temp, mu) for temp in (250., 300.) for mu in (-.1, 0., .1)]
    for row in data["rows"]:
        assert row["status"] == "ok" and row["channel"] == "total"
        assert abs(row["G_over_G0"] - .4) < 1e-8
        assert abs(row["S_uV_per_K"]) < 1e-5
        assert row["T_mu"] == row["T_EF"] == .4
        expected = .4 * (math.pi * KB_EV_PER_K * row["temperature_K"]) ** 2 / 3
        assert row["L2_eV2"] == pytest.approx(expected, rel=1e-9)
    assert successful(data, strict=True)
    assert data == build_response([root], temperatures_k=[250., 300.], delta_mu_ev=[-.1, 0., .1])


def test_r06_nonuniform_grid_translation_matches_raw_moment_transform(workdir):
    e = np.r_[np.linspace(-1., -.04, 350, endpoint=False), np.linspace(-.04, 1., 1301)]
    tau = .25 + .45 / (1 + ((e - .078) / .038) ** 2)
    root = archive(workdir / "r", energy=e, values=tau)
    original = [(0., x, t) for x, t in zip(e.tolist(), tau.tolist())]
    mirrored = archive(workdir / "mirrored", energy=-e[::-1], values=tau[::-1])
    for delta in (-.083, .0455):
        row, = build_response([root], temperatures_k=[310], delta_mu_ev=[delta])["rows"]
        other, = build_response([mirrored], temperatures_k=[310], delta_mu_ev=[-delta])["rows"]
        m = shifted_moments(original, 310., delta)
        assert row["L0"] == pytest.approx(m["L0"], abs=1e-12)
        assert row["L1_eV"] == pytest.approx(m["L1"] - delta * m["L0"], abs=1e-12)
        assert row["L2_eV2"] == pytest.approx(m["L2"] - 2*delta*m["L1"] + delta**2*m["L0"], abs=1e-12)
        assert row["G_S"] == pytest.approx(other["G_S"], rel=1e-10)
        assert row["k_e_pW_per_K"] == pytest.approx(other["k_e_pW_per_K"], rel=1e-10)
        assert row["S_uV_per_K"] == pytest.approx(-other["S_uV_per_K"], abs=1e-9)
        assert row["T_EF"] == pytest.approx(np.interp(0., e, tau))
        assert row["T_mu"] == pytest.approx(np.interp(delta, e, tau))


def test_r05_zero_temperature_and_out_of_range_do_not_poison_grid(workdir):
    root = archive(workdir / "r", energy=[-1., 0., .5], values=[[.1, .2], [.2, .4], [.8, .6]])
    data = build_response([root], temperatures_k=[0.], delta_mu_ev=[-.25, .25, 1.])
    total, up, down = (r for r in data["rows"] if r["delta_mu_eV"] == .25)
    assert total["T_EF"] == pytest.approx(.3) and total["T_mu"] == pytest.approx(.5)
    assert total["T_mu_method"] == "linear interpolation"
    assert total["G_over_G0"] == pytest.approx(.5)
    assert total["G_S"] == pytest.approx(up["G_S"] + down["G_S"])
    assert all(total[k] is None for k in ("L0", "L1_eV", "L2_eV2", "S_uV_per_K",
                                          "k_e_pW_per_K", "ZT_electronic", "power_factor_W_per_K2"))
    assert "zero_temperature" in total["reason_codes"]
    outside = [r for r in data["rows"] if r["delta_mu_eV"] == 1.]
    assert len(outside) == 3
    for r in outside:
        assert r["status"] == "unavailable" and "mu_out_of_range" in r["reason_codes"]
        assert r["T_mu"] is r["G_S"] is None and r["T_EF"] is not None
    assert successful(data) and not successful(data, strict=True)
    outside_only = build_response([root], temperatures_k=[0], delta_mu_ev=[-.99e2])
    assert not successful(outside_only)
    assert successful(build_response([root], temperatures_k=[0], delta_mu_ev=[.25]), strict=True)


def test_r05_independent_cutoff_and_quadrature_gates(workdir):
    # ±6 kBT: Fermi mass and |x| mass pass 95%, x² mass does not.
    e = np.linspace(-6., 6., 601) * KB_EV_PER_K * 300.
    root = archive(workdir / "narrow", energy=e)
    data = build_response([root], temperatures_k=[100, 300, 1200])
    fine, truncated, hot = data["rows"]
    assert fine["status"] == "ok"
    assert truncated["G_S"] > 0 and truncated["S_uV_per_K"] is not None
    assert truncated["power_factor_W_per_K2"] is not None
    assert truncated["k_e_pW_per_K"] is truncated["L2_eV2"] is truncated["ZT_electronic"] is None
    assert "L2_kernel_failed" in truncated["reason_codes"]
    assert hot["G_S"] is None and "thermal_window_failed" in hot["reason_codes"]
    assert not fine["check_flags"] and not successful(data, strict=True)
    assert {c["temperature_K"] for c in data["checks"] if c["axis"] == "thermal_window"} == {100, 300, 1200}
    assert all(c["status"] == "not_assessed" for c in data["checks"] if c["axis"] == "higher_moments")
    sparse = archive(workdir / "sparse", energy=np.linspace(-1., 1., 11))
    row, = build_response([sparse], temperatures_k=[10.])["rows"]
    assert row["T_mu"] == pytest.approx(.5) and row["G_over_G0"] is None
    assert "fermi_quadrature_failed" in row["reason_codes"]


def test_r05_unresolved_denominator_keeps_conductance(workdir):
    root = archive(workdir / "tiny", values=np.full(400, 1e-25))
    row, = build_response([root], temperatures_k=[300])["rows"]
    assert row["G_S"] > 0 and row["S_uV_per_K"] is row["ZT_electronic"] is None
    assert "unresolved_conductance" in row["reason_codes"]


def test_unrepresentable_thermal_scale_only_disables_one_point(workdir, capsys):
    root = archive(workdir / "tiny-temperature", values=np.full((400, 2), .4))
    data = _call(capsys, [root], workdir / "out", "--temperatures-k=5e-324,300")
    assert len(data["rows"]) == 6
    for row in data["rows"][:3]:
        assert row["G_S"] is None and row["reason_codes"] == ["numerical_range"]
        assert row["temperature_K"] == 5e-324
    assert all(r["status"] == "ok" for r in data["rows"][3:])
    assert not successful(data, strict=True)


@pytest.mark.parametrize("opt,values", [
    ("--temperatures-k", "-1"), ("--temperatures-k", "0,nan"), ("--temperatures-k", "1,,300"),
    ("--delta-mu-ev", "0,inf"), ("--delta-mu-ev", ""), ("--delta-mu-ev", "a"),
])
def test_invalid_scan_rejected_before_writing(workdir, capsys, opt, values):
    root = archive(workdir / "r")
    out = workdir / "out"
    reply = _call(capsys, [root], out, f"{opt}={values}", code=1)
    assert opt in reply["error"] and not out.exists()


def test_scan_cli_export_repeats_and_masks_gaps(workdir, capsys):
    pytest.importorskip("matplotlib")
    root = archive(workdir / "r")
    before = _snapshot(root)
    out = workdir / "out"
    report = _call(capsys, [root], out, "--temperatures-k", "300,0,300,250",
                   "--delta-mu-ev=-2,-0.1,0,0.1", "--plot", "--strict", code=1)
    assert len(report["rows"]) == 12 and read_json(out / "response.json")["rows"] == report["rows"]
    assert (out / "response.png").read_bytes().startswith(b"\x89PNG")
    assert not (out / "k_contributions.csv").exists()
    with (out / "response.csv").open(encoding="utf-8-sig", newline="") as stream:
        records = list(csv.DictReader(stream))
    assert len(records) == 12
    assert all(r["G_S"] == "" for r in records if float(r["delta_mu_eV"]) == -2)
    again = workdir / "again"
    _call(capsys, [root], again, "--temperatures-k=0,250,300", "--delta-mu-ev=0,.1,-2,-.1")
    assert all(sha(again / name) == sha(out / name) for name in ("response.json", "response.csv"))
    assert before == _snapshot(root)


def test_only_original_condition_receives_archived_evidence(comparison_files, workdir):
    ref, thin, checks = comparison_files
    data = build_response([ref], temperatures_k=[250., 300.], delta_mu_ev=[0., .05], checks=checks)
    assert {r["original_verdict"] for r in data["sources"]} == {"inconclusive"}
    for c in data["checks"]:
        if c["axis"] in ("kconv", "thickness") and c["status"] in ("passed", "failed"):
            assert (c["temperature_K"], c["delta_mu_eV"]) == (300., 0.)
    assert [r["check_flags"] for r in data["rows"]] == [[], [], ["thickness_failed"], []]
    assert not successful(data, strict=True)
    shifted = build_response([ref], temperatures_k=[250], checks=checks)
    assert not successful(shifted, strict=True)
    assert shifted["rows"][0]["G_S"] > 0
    assert any(c["requested"] and c["status"] == "not_assessed" for c in shifted["checks"])
    with pytest.raises(ValueError, match="--out"):
        export(shifted, thin / "should-not-write")


def test_shared_requested_grid_deduplicates_same_spectrum_not_source(workdir):
    pytest.importorskip("matplotlib")
    a = archive(workdir / "a", temperature=250.)
    b = archive(workdir / "b", temperature=300., job="234")
    data = build_response([b, a], temperatures_k=[300., 280.])
    assert len(data["rows"]) == 4 and data["sources"][1]["duplicate_of"] == data["sources"][0]["source_id"]
    assert data["summary"]["unique_spectra"] == 1
    export(data, workdir / "out", plot=True)
    assert (workdir / "out/response.png").is_file()
    assert not (workdir / "out/response-002.png").exists()


def test_shift_curves_split_distinct_spectra_and_mark_fixed_temperature(workdir, monkeypatch):
    figure = pytest.importorskip("matplotlib.figure")
    a = archive(workdir / "a", temperature=250.)
    b = archive(workdir / "b", values=np.full(400, .3), job="234")
    data = build_response([a, b], delta_mu_ev=[-.1, .015, .1])
    figures = {}
    monkeypatch.setattr(figure.Figure, "savefig", lambda self, path, **kw: figures.update({path.name: self}))
    export(data, workdir / "curves", plot=True)
    assert list(figures) == ["response.png", "response-002.png"]
    for fig, temp in zip(figures.values(), (250, 300)):
        np.testing.assert_allclose(fig.axes[0].lines[0].get_xdata(), [-.1, .015, .1])
        assert any(f"{temp} K" in t.get_text() for t in fig.texts)


def test_plot_data_gaps_do_not_become_zero_or_connect_across_missing_cells(workdir, monkeypatch):
    figure = pytest.importorskip("matplotlib.figure")
    root = archive(workdir / "r")
    figures = []
    save = figure.Figure.savefig

    def observe(self, *args, **kwargs):
        figures.append(self)
        save(self, *args, **kwargs)

    monkeypatch.setattr(figure.Figure, "savefig", observe)
    a = build_response([root], temperatures_k=[0, 1, 300])
    export(a, workdir / "curve", plot=True)
    y = figures[0].axes[0].lines[0].get_ydata()
    assert np.isfinite(y[[0, 2]]).all() and np.isnan(y[1])
    b = build_response([root], temperatures_k=[0, 300], delta_mu_ev=[-2, 0., .2])
    export(b, workdir / "map", plot=True)
    g, s = [ax.collections[0].get_array().reshape(2, 3) for ax in figures[1].axes[:2]]
    assert np.ma.getmaskarray(g)[:, 0].all() and not np.ma.getmaskarray(g)[:, 1:].any()
    assert np.ma.getmaskarray(s)[0].all() and np.isfinite(s[1, 1])
