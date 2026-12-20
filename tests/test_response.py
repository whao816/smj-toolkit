"""A2 / R02–R04: synthetic collected runs, without solvers or personal files."""
import math

import numpy as np
import pytest

from smj.siesta.io import dump, read_json, sha


def archive(root, backend="aitranss", *, energy=None, values=None, job="123",
            verdict=None, temperature=300., metadata=None, protocol="a" * 64):
    """Write the two terminal receipts, including legacy Windows input keys."""
    energy = np.asarray(energy if energy is not None else np.linspace(-1, 1, 400))
    values = np.asarray(values if values is not None else .5 + .2 * energy)
    if values.ndim == 1:
        values = values[:, None]
    tb = backend == "transiesta"
    stage = "tbtrans_te" if tb else "aitranss_te"
    folder = root / stage
    folder.mkdir(parents=True)
    result = dict(temperature_K=temperature, points=len(energy))
    if verdict is not None:
        result["physical_verdict"] = verdict
    if tb:
        cols = ["E_minus_EF_eV", *(["T_per_spin"] if values.shape[1] == 1 else ["T_up", "T_down"])]
        table = folder / "transmission.tsv"
        np.savetxt(table, np.column_stack((energy, values)), delimiter="\t", header="\t".join(cols))
        meta = dict(spin="unpolarized" if values.shape[1] == 1 else "collinear", columns=cols,
                    transmission_unit="dimensionless", fermi_eV=2.1, files={table.name: sha(table)})
        meta.update(metadata or {})
        path = dump(folder / "spectrum.json", meta)
        result.update(backend=backend, spin=meta["spin"], spectrum_sha256=sha(path),
                      source_files={table.name: sha(table)}, fermi_eV=2.1)
    else:
        # Absolute Hartree deliberately has no zero on this grid.
        np.savetxt(folder / "TE.dat", np.column_stack((energy / 27.211386 - .17, energy, values)))
    hashes = {p.name: sha(p) for p in folder.iterdir()}
    (root / "junction_analyze").mkdir()
    path = dump(root / "junction_analyze/results.json", result)
    dump(root / "run_spec.json", dict(protocol_sha256=protocol, config={"transport": {"backend": backend}}))
    dump(root / "state.json", dict(backend=backend, stages={
        stage: dict(status="collected", job_id=job, outputs_sha256=hashes, protocol_sha256=protocol),
        "junction_analyze": dict(status="collected", outputs_sha256={"results.json": sha(path)},
                                 inputs_sha256={f"C:\\original\\{stage}\\{k}": v for k, v in hashes.items()}),
    }))
    return root


def test_r02_same_grid_mirrored_and_interpolated(workdir):
    from smj.response import build_response, load_spectrum

    e = np.linspace(-1, 1, 400)
    t = .5 + .2 * e
    a = archive(workdir / "a", energy=e[::-1], values=t[::-1])
    b = archive(workdir / "b", "transiesta", energy=e, values=t)
    c = archive(workdir / "c", energy=e, values=t[::-1])
    spectrum = load_spectrum(a)
    np.testing.assert_array_equal(spectrum.energy_eV, e)
    assert spectrum.channels.shape == (400, 1)
    runs = build_response([a, b, c])
    x, y, z = runs["rows"]
    assert x["channel"] == "total" and x["status"] == "ok"
    assert x["T_EF_method"] == "linear interpolation"
    assert x["T_EF"] == x["T_mu"] == pytest.approx(.5)
    assert x["T_nearest"] != pytest.approx(.5)
    assert x["nearest_energy_eV"] != 0
    assert x["S_uV_per_K"] < 0
    for key in ("T_EF", "L0", "L1_eV", "L2_eV2", "G_S", "S_uV_per_K", "k_e_pW_per_K",
                "power_factor_W_per_K2", "ZT_electronic"):
        assert y[key] == pytest.approx(x[key], rel=1e-10, abs=1e-24)
        assert z[key] == pytest.approx((-1 if key in ("L1_eV", "S_uV_per_K") else 1) * x[key],
                                       rel=1e-10, abs=1e-24)
    assert runs["sources"][0]["input_energy_order"] == "descending"
    assert runs["sources"][1]["spectrum_sha256"] == sha(b / "tbtrans_te/transmission.tsv")
    assert runs["sources"][1]["metadata_sha256"] == sha(b / "tbtrans_te/spectrum.json")


def test_r03_combine_before_open_circuit():
    from smj.response import combine_moments

    # L1/L0 = -S*T; choose L2 independent of L1, to expose an erroneous sum of K.
    result = combine_moments([(.8, -.0024, .0016), (.2, .0006, .0004)], 300.)
    total, up, down = (result[k] for k in ("total", "up", "down"))
    assert [r["L0"] for r in (total, up, down)] == pytest.approx([.5, .8, .2])
    assert [r["G_over_G0"] for r in (total, up, down)] == pytest.approx([.5, .4, .1])
    assert [r["S_uV_per_K"] for r in (total, up, down)] == pytest.approx([6, 10, -10])
    g0 = 2 * 1.602176634e-19 ** 2 / 6.62607015e-34
    k = g0 * (.001 - .0009 ** 2 / .5) / 300
    assert total["k_e_pW_per_K"] == pytest.approx(k * 1e12, rel=1e-10)
    assert total["k_e_pW_per_K"] != pytest.approx(up["k_e_pW_per_K"] + down["k_e_pW_per_K"])
    assert total["ZT_electronic"] == pytest.approx(.5 * g0 * (6e-6)**2 * 300 / k, rel=1e-10)
    # One energy carries all weight: undefined ZT, but G, S and GS² still exist.
    degenerate = combine_moments([(1., .125, .015625)], 300.)["total"]
    assert degenerate["ZT_electronic"] is None and degenerate["power_factor_W_per_K2"] > 0


@pytest.mark.parametrize("backend", ["aitranss", "transiesta"])
def test_r03_channels_and_tolerance(workdir, backend):
    from smj.response import build_response

    e = np.linspace(-1, 1, 401)
    t = np.column_stack((1.6 - .3 * e, .6 + .3 * e))
    t[0, 0] = -1.e-13
    data = build_response([archive(workdir / "a", backend, energy=e, values=t)])
    rows = {r["channel"]: r for r in data["rows"]}
    assert set(rows) == {"total", "up", "down"}
    assert rows["total"]["T_EF_method"] == "sampled"
    assert rows["total"]["T_EF"] == pytest.approx(1.1)
    assert rows["total"]["G_over_G0"] == pytest.approx(1.1)
    assert rows["up"]["G_over_G0"] == pytest.approx(.8)
    assert rows["down"]["G_over_G0"] == pytest.approx(.3)
    assert rows["up"]["S_uV_per_K"] > 0 > rows["down"]["S_uV_per_K"]
    assert data["sources"][0]["clipped_count"] == 1
    assert data["parameters"]["negative_tolerance"] == 1e-12


def test_r04_hand_units_and_denominators():
    from smj.response import power_metrics

    for s in (-20., 20.):
        pf, zt = power_metrics(1e-5, s, 12., 300.)
        assert pf == pytest.approx(4e-15, abs=1e-28) and zt == pytest.approx(.1)
    assert power_metrics(1e-5, 0., 12., 300.) == (0., 0.)
    for invalid in (None, 0., -1., math.inf, math.nan):
        pf, zt = power_metrics(1e-5, -20., invalid, 300.)
        assert pf == pytest.approx(4e-15, abs=1e-28) and zt is None
    assert power_metrics(1e-5, None, 12., 300.) == (None, None)


@pytest.mark.parametrize("backend", ["aitranss", "transiesta"])
@pytest.mark.parametrize("case", ["nan", "duplicate", "negative", "missing_spin", "no_ef"])
def test_bad_spectra_never_return_conductance(workdir, backend, case):
    from smj.response import build_response

    e = np.linspace(-1, 1, 101)
    t = np.ones_like(e)
    if case == "nan":
        t[37] = np.nan
    elif case == "negative":
        t[1] = -1.e-5
    elif case == "duplicate":
        e[54] = e[53]
    elif case == "no_ef":
        e += 2
    root = archive(workdir / "bad", backend, energy=e, values=t)
    if case == "missing_spin":
        path = root / "run_spec.json"
        spec = read_json(path)
        spec["config"]["molecule"] = {"multiplicity": 1, "broken_symmetry": True}
        dump(path, spec)
    report = build_response([root])
    row, = report["rows"]
    assert row["status"] in ("invalid", "unavailable") and row["G_S"] is None
    assert row["reason_codes"] and report["issues"][0]["source_id"] == row["source_id"]


@pytest.mark.parametrize("meta", [
    {"spin": "collinear"}, {"columns": ["E_Ha", "T_per_spin"]},
    {"transmission_unit": "S"}, {"files": {"transmission.tsv": "f" * 64}},
    {"sources": [{"chemical_potentials_relative_eV": [0., .1]}]},
])
def test_tbtrans_inconsistent_metadata(workdir, meta):
    from smj.response import build_response

    root = archive(workdir / "bad", "transiesta", metadata=meta)
    row, = build_response([root])["rows"]
    assert row["status"] == "invalid" and row["T_EF"] is None


def test_zero_transmission_and_zero_thermopower_are_distinct(workdir):
    from smj.response import build_response, combine_moments

    root = archive(workdir / "zero", values=np.zeros(400))
    row, = build_response([root])["rows"]
    assert row["G_S"] == 0 and row["S_uV_per_K"] is row["ZT_electronic"] is None
    assert row["status"] == "partial" and row["reason_codes"]
    row = combine_moments([(.4, 0., .001)], 300.)["total"]
    assert row["power_factor_W_per_K2"] == row["ZT_electronic"] == 0


def test_stale_report_is_not_the_verdict_of_the_current_spectrum(workdir):
    from smj.response import build_response

    root = archive(workdir / "run")
    dump(root / "manifest.json", {"verdict": {"physics_verdict": "passed"}, "stages": {
        "aitranss_te": {"files": [{"name": "TE.dat", "sha256": sha(root / "aitranss_te/TE.dat")}]},
        "junction_analyze": {"files": [{"name": "results.json", "sha256": "0" * 64}]},
    }})
    data = build_response([root])
    assert data["sources"][0]["original_verdict"] is None
    assert data["sources"][0]["manifest_verdict"] == "passed"
    assert any(i["code"] == "unbound_verdict" for i in data["issues"])


def test_grid_and_spin_header_must_match_archive(workdir):
    from smj.response import build_response

    root = archive(workdir / "tb", "transiesta")
    np.savetxt(root / "tbtrans_te/energies.dat", np.linspace(-1, 1, 400) + .1)
    a = archive(workdir / "aims")
    p = a / "state.json"
    s = read_json(p)
    s["stages"]["aitranss_te"]["results"] = {"aitranss_te": {"transmission_channels": 2}}
    dump(p, s)
    report = build_response([root, a])
    assert all(r["status"] == "invalid" for r in report["rows"])


def test_tbtrans_run_spec_cannot_disagree_with_channel_count(workdir):
    from smj.response import build_response

    root = archive(workdir / "tb", "transiesta")
    path = root / "run_spec.json"
    spec = read_json(path)
    spec["config"]["siesta"] = {"spin": "collinear"}
    dump(path, spec)
    row, = build_response([root])["rows"]
    assert row["status"] == "invalid" and row["G_S"] is None


def test_legacy_open_shell_override_does_not_imply_degeneracy(workdir):
    from smj.response import build_response

    root = archive(workdir / "external")
    state = read_json(root / "state.json")
    state["stages"]["aitranss_te"]["results"] = {
        "aitranss_te": {"transmission_channels": 1, "single_channel_allowed": True}}
    dump(root / "state.json", state)
    row, = build_response([root])["rows"]
    assert row["G_S"] is None and "missing_spin_channel" in row["reason_codes"]


def test_manifest_must_match_protocol_even_for_identical_files(workdir):
    from smj.response import build_response

    root = archive(workdir / "old")
    manifest = {"verdict": {"physics_verdict": "passed"}, "stages": {},
                "provenance": {"protocol_sha256": "c" * 64}}
    for stage, name in (("aitranss_te", "TE.dat"), ("junction_analyze", "results.json")):
        manifest["stages"][stage] = {"files": [{"name": name, "sha256": sha(root / stage / name)}]}
    dump(root / "manifest.json", manifest)
    data = build_response([root])
    assert data["sources"][0]["original_verdict"] is None
    assert any(i["code"] == "unbound_verdict" for i in data["issues"])


def test_sparse_single_nonzero_point_has_no_resolvable_zt(workdir):
    from smj.response import build_response

    values = np.zeros(401)
    values[207] = .3
    root = archive(workdir / "sparse", energy=np.linspace(-1., 1., 401), values=values)
    row, = build_response([root])["rows"]
    assert row["G_S"] > 0 and row["power_factor_W_per_K2"] > 0
    assert row["ZT_electronic"] is None and "undefined_zt" in row["reason_codes"]


def test_original_temperature_not_production_default(workdir):
    from smj.response import build_response

    warm = archive(workdir / "warm", temperature=245.)
    cold = archive(workdir / "cold", temperature=0.)
    data = build_response([warm, cold])
    assert all(s["duplicate_of"] is None for s in data["sources"])
    zero, finite = data["rows"]
    assert zero["G_over_G0"] == pytest.approx(.5)
    assert zero["S_uV_per_K"] is zero["ZT_electronic"] is None
    assert finite["temperature_K"] == 245 and finite["S_uV_per_K"] < 0
