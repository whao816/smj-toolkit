"""C1 / F01–F03: synthetic collected spectra, no solver or historical files."""
import numpy as np
import pytest

from smj.response import build_response
from smj.siesta.io import dump
from test_response import archive


def measure(root, e, t, *, backend="aitranss", windows=((-1, 1),), temps=None, shifts=None, **kwargs):
    from smj.features import build_features

    run = archive(root / "run", backend, energy=e, values=t)
    doc = build_response([run], temperatures_k=temps, delta_mu_ev=shifts)
    return build_features(dump(root / "response.json", doc), windows, **kwargs)


def interior(data):
    return [r for r in data["extrema"] if r["kind"] != "boundary"]


def test_f01_flat_single_and_plateau_original_indices(workdir):
    e = np.linspace(-1, 1, 401)
    assert not measure(workdir / "flat", e, np.ones_like(e))["extrema"]
    peak, = interior(measure(workdir / "single", e, np.exp(-((e-.172)/.1)**2)))
    assert peak["kind"] == "peak" and peak["status"] == "ok"
    assert abs(peak["energy_eV"] - .172) <= peak["local_step_eV"]
    t = np.minimum(.5, 1 - abs(e))
    order = np.random.default_rng(3).permutation(len(e))
    result = measure(workdir / "plateau", e[order], t[order])
    peak, = interior(result)
    assert (peak["start_eV"], peak["end_eV"], peak["energy_eV"]) == (-.5, .5, 0.)
    np.testing.assert_array_equal(e[order][peak["original_indices"]], e[100:301])
    assert not result["pairs"]


def test_f01_boundary_and_sparse_samples_are_not_resolved(workdir):
    e = np.linspace(-1, 1, 401)
    result = measure(workdir / "edge", e, 1-e**2, windows=[(-1, 0)])
    assert not interior(result) and not result["pairs"]
    assert result["extrema"][-1]["energy_eV"] == 0.
    assert all("window_boundary" in r["reason_codes"] for r in result["extrema"])
    sparse = measure(workdir / "few", [-1, 0, 1], [.3, .8, .3])
    assert "undersampled" in interior(sparse)[0]["reason_codes"]
    assert sparse["windows"][0]["L0_window"] is None
    crowded = measure(workdir / "close", e, np.where(e == 0, 0., np.where(abs(e) < .008, 1., .1)))
    assert all("undersampled" in r["reason_codes"] for r in interior(crowded))
    assert not any(r["spacing_eV"] is not None for r in crowded["pairs"])


@pytest.mark.parametrize("backend", ["aitranss", "transiesta"])
@pytest.mark.parametrize("floor", [0., 1e-20, .02])
def test_f02_analytic_shape_spacing_and_contrast(workdir, backend, floor):
    e = np.linspace(-1, 1, 401)
    x = e / .25
    result = measure(workdir, e, (1+x)**2/(2*(1+x*x)) + floor, backend=backend)
    dip, peak = interior(result)
    assert [dip["kind"], peak["kind"]] == ["dip", "peak"]
    pair, = result["pairs"]
    assert (pair["dip_eV"], pair["peak_eV"], pair["spacing_eV"]) == (-.25, .25, .5)
    assert pair["T_peak"] == 1 + floor and pair["T_dip"] == floor
    if floor < 1e-15:
        assert pair["contrast"] is None and "unresolved_dip" in pair["reason_codes"]
    else:
        assert pair["contrast"] == pytest.approx(51)
    assert result["windows"][0]["L0_fraction"] == 1.


def test_f02_ambiguous_peak_dip_peak(workdir):
    e = np.linspace(-1, 1, 401)
    result = measure(workdir, e, 1-(e**2-.25)**2)
    assert len(interior(result)) == 3 and len(result["pairs"]) == 2
    for candidate in result["pairs"]:
        assert "ambiguous_neighbors" in candidate["reason_codes"]
        assert candidate["spacing_eV"] is candidate["contrast"] is None


@pytest.mark.parametrize("slope,expected", [(.2, .5), (-.2, -.5), (0., 0.)])
def test_f03_interpolation_sign_and_fixed_reference(workdir, slope, expected):
    e = np.linspace(-1, 1, 400)
    t = np.maximum(0., .4 + slope * e / .25)
    data = measure(workdir, e, t, center_ev=0, epsilon_ev=.25, shifts=[-.1, 0., .1])
    row, = data["rows"]
    assert row["A"] == pytest.approx(expected)
    assert row["T_plus"] == pytest.approx(.4+slope)
    assert row["T_minus"] == pytest.approx(.4-slope)
    assert row["plus_method"] == row["minus_method"] == "linear interpolation"
    assert len(data["windows"]) == 3


@pytest.mark.parametrize("eps,reason", [(.1, "unresolved_sum"), (1.1, "asymmetry_out_of_range")])
def test_f03_no_ratio_or_extrapolation(workdir, eps, reason):
    e = np.linspace(-1, 1, 401)
    data = measure(workdir, e, np.full_like(e, 1e-20), center_ev=0, epsilon_ev=eps)
    row, = data["rows"]
    assert row["A"] is None and reason in row["reason_codes"]
    assert data["windows"][0]["L0_window"] > 0
    assert data["windows"][0]["L0_fraction"] is None


def test_f02_cut_trapezoids_nonuniform_spin_shift_and_overlap(workdir):
    e = np.linspace(-1, 1, 801)
    e[1:-1:2] += .0004
    t = np.column_stack([.8 + .05*e, .2 - .05*e])
    edge = .0011
    data = measure(workdir, e, t, windows=[(-1, edge), (edge, 1), (-1, 1), (-1, 1)],
                   temps=[0, 300], shifts=[-.1, .1], center_ev=0., epsilon_ev=.25)
    assert data["parameters"]["overlapping_windows"] and len(data["rows"]) == 3
    assert len(data["windows"]) == 36
    for row in data["windows"]:
        if not row["temperature_K"]:
            assert row["L0_window"] is None and "zero_temperature" in row["reason_codes"]
    for delta in (-.1, .1):
        parts = {}
        for ch in ("total", "up", "down"):
            selected = {(r["low_eV"], r["high_eV"]): r for r in data["windows"]
                        if r["channel"] == ch and r["temperature_K"] and r["delta_mu_eV"] == delta}
            left, right, full = (selected[k] for k in ((-1, edge), (edge, 1), (-1, 1)))
            assert left["L0_window"] + right["L0_window"] == pytest.approx(full["L0_full"], rel=1e-12)
            assert full["L0_fraction"] == 1
            assert (left["L0_fraction"] > .9 if delta < 0 else left["L0_fraction"] < .1)
            parts[ch] = left["L0_window"]
        assert parts["total"] == pytest.approx((parts["up"] + parts["down"])/2)
        # Independent integral inside the split cell, not just a sum rule.
        from smj.junction.landauer import minus_fermi_derivative
        y = np.array([.5 * minus_fermi_derivative(float(v-delta), 300) for v in e])
        z = np.r_[e[e < edge], edge]
        yy = np.interp(z, e, y)
        assert parts["total"] == pytest.approx(np.dot(np.diff(z), (yy[:-1]+yy[1:])/2), abs=1e-13)


def test_clipped_disjoint_and_subgrid_windows(workdir):
    e = np.linspace(-1, 1, 401)
    data = measure(workdir, e, .5 + .1*e, windows=[(-2, 1), (2, 3), (.001, .002)])
    full, tiny, outside = data["windows"]
    assert full["L0_fraction"] == 1 and "window_clipped" in full["reason_codes"]
    assert (full["low_eV"], full["high_eV"]) == (-1., 1.)
    assert tiny["L0_window"] > 0 and "undersampled" in data["intervals"][1]["reason_codes"]
    assert outside["L0_fraction"] is outside["L0_window"] is None
    assert "window_out_of_range" in outside["reason_codes"]
