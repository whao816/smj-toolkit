"""A3 / R07. No raw k samples can be inferred from a normalized TSV."""
import csv
import math

import numpy as np
import pytest

from smj.response import build_response, successful
from smj.siesta.io import dump, read_json, sha
from test_response import archive
from test_response_cli import _call, _snapshot
from test_siesta_spectrum import netcdf


def k_archive(root, *, spin=False, averaged=False, problem=None):
    grid = np.linspace(-1., 1., 401)
    channels = [np.tile(np.array([[.2], [.6]]), (1, len(grid)))]
    if spin:
        channels.append(np.array([.1 + .05 * grid, .3 + .10 * grid]))
    values = np.column_stack([np.array([.25, .75]) @ c for c in channels])
    if problem == "transmission":
        values[20, 0] += .05
    archive(root, "transiesta", energy=grid, values=values)
    d = root / "tbtrans_te"
    metadata, result, state = (read_json(p) for p in (
        d / "spectrum.json", root / "junction_analyze/results.json", root / "state.json"))
    transport, analysis = state["stages"]["tbtrans_te"], state["stages"]["junction_analyze"]
    names = ["device.TBT_UP.nc", "device.TBT_DN.nc"] if spin else ["device.TBT.nc"]
    for i, name in enumerate(names):
        if averaged or problem == "av_dimensions":
            name = name[:-3] + ".AV.nc"
        weights = {"negative": (-.25, 1.25), "sum": (.25, .7)}.get(problem, (.25, .75))
        shifted = grid + (.001 if problem == "grid" and i == 1 else 0)
        netcdf(d / name, shifted, values[:, i] if averaged else channels[i], unit="eV",
               weights=weights, k_shift=.1 if problem == "points" and i == 1 else 0.,
               mu=(.1, 0.) if problem == "bias" else (0., 0.))
        digest = sha(d / name)
        for mapping in (transport["outputs_sha256"], result["source_files"], metadata["files"]):
            mapping[name] = digest
    result["spectrum_sha256"] = sha(dump(d / "spectrum.json", metadata))
    analysis["inputs_sha256"] = dict(metadata["files"].items())
    analysis["inputs_sha256"]["spectrum.json"] = result["spectrum_sha256"]
    transport["outputs_sha256"]["spectrum.json"] = result["spectrum_sha256"]
    analysis["outputs_sha256"]["results.json"] = sha(dump(root / "junction_analyze/results.json", result))
    dump(root / "state.json", state)
    return root


def test_r07_raw_contributions_export_only_when_requested(workdir, capsys):
    root = k_archive(workdir / "k")
    before = _snapshot(root)
    out = workdir / "out"
    data = _call(capsys, [root], out, "--k-resolved", "--strict")
    total, = data["rows"]
    assert total["G_over_G0"] == pytest.approx(.5)
    assert data["sources"][0]["k_status"] == "ok"
    assert any(f["path"] == "tbtrans_te/device.TBT.nc" and f["sha256"] == sha(root / f["path"])
               for f in data["sources"][0]["files"])
    a, b = data["k_contributions"]
    assert [a["k_index"], b["k_index"]] == [0, 1]
    assert [a["weight"], b["weight"]] == [.25, .75]
    assert [a["kx"], b["kx"]] == [0., .5]
    assert [a["L0_unweighted"], b["L0_unweighted"]] == pytest.approx([.2, .6])
    assert [a["L0_weighted"], b["L0_weighted"]] == pytest.approx([.05, .45])
    with (out / "k_contributions.csv").open(encoding="utf-8-sig") as stream:
        flat = list(csv.DictReader(stream))
    assert len(flat) == 2 and math.fsum(float(k["G_over_G0_contribution"]) for k in flat) == pytest.approx(.5)
    assert before == _snapshot(root)


def test_r07_spin_contributions_sum_once_per_grid_point(workdir):
    root = k_archive(workdir / "k", spin=True)
    data = build_response([root], k_resolved=True, temperatures_k=[0, 250, 300], delta_mu_ev=[-.1, 0., .11])
    assert len(data["k_contributions"]) == 36
    assert {r["channel"] for r in data["k_contributions"]} == {"up", "down"}
    for row in data["rows"]:
        ks = [r for r in data["k_contributions"] if r["temperature_K"] == row["temperature_K"]
              and r["delta_mu_eV"] == row["delta_mu_eV"]
              and row["channel"] in ("total", r["channel"])]
        assert math.fsum(r["G_over_G0_contribution"] for r in ks) == pytest.approx(row["G_over_G0"], abs=1e-12)
        assert all(r["G_over_G0_contribution"] == pytest.approx(r["L0_weighted"] / 2) for r in ks)


@pytest.mark.parametrize("kind", ["aims", "tsv", "averaged", "missing_file"])
def test_r07_no_k_information_preserves_total(workdir, capsys, kind):
    if kind in ("aims", "tsv"):
        root = archive(workdir / "r", "aitranss" if kind == "aims" else "transiesta")
    else:
        root = k_archive(workdir / "r", averaged=kind == "averaged")
        if kind == "missing_file":
            (root / "tbtrans_te/device.TBT.nc").unlink()
    out = workdir / "out"
    data = _call(capsys, [root], out, "--k-resolved", "--strict", code=1)
    assert data["rows"][0]["G_over_G0"] == pytest.approx(.5)
    assert data["sources"][0]["k_status"] == "unavailable"
    assert any(i["code"] == "k_data_unavailable" for i in data["issues"])
    assert data["k_contributions"] == [] and successful(data)
    with (out / "k_contributions.csv").open(encoding="utf-8-sig") as stream:
        assert not list(csv.DictReader(stream))


@pytest.mark.parametrize("problem", ["negative", "sum", "points", "grid", "bias", "transmission", "av_dimensions"])
def test_r07_reject_inconsistent_raw_data(workdir, problem):
    root = k_archive(workdir / "k", spin=True, problem=problem)
    data = build_response([root], k_resolved=True)
    assert not successful(data)
    assert data["sources"][0]["k_status"] == "invalid"
    assert not data["k_contributions"]
    assert any(i["code"] == "k_data_invalid" for i in data["issues"])


def test_r07_hash_mismatch_only_consulted_on_request(workdir):
    root = k_archive(workdir / "k")
    with (root / "tbtrans_te/device.TBT.nc").open("ab") as stream:
        stream.write(b"tampered")
    assert successful(build_response([root]), strict=True)
    report = build_response([root], k_resolved=True)
    assert not successful(report) and not report["k_contributions"]
    assert report["rows"][0]["reason_codes"] == ["hash_mismatch"]


def test_r07_raw_receipts_include_analysis_inputs_if_present(workdir):
    root = k_archive(workdir / "k")
    state = read_json(root / "state.json")
    state["stages"]["junction_analyze"]["inputs_sha256"]["device.TBT.nc"] = "f" * 64
    dump(root / "state.json", state)
    assert successful(build_response([root]), strict=True)
    data = build_response([root], k_resolved=True)
    assert data["rows"][0]["reason_codes"] == ["hash_mismatch"]
    assert not successful(data) and not data["k_contributions"]


def test_r07_mixed_grid_keeps_only_usable_k_points(workdir, capsys):
    a = archive(workdir / "a")
    b = k_archive(workdir / "b")
    data = _call(capsys, [b, a], workdir / "out", "--k-resolved", "--temperatures-k=0,300",
                 "--delta-mu-ev=-2,0", "--strict", code=1)
    assert successful(data) and not successful(data, strict=True)
    assert [s["k_status"] for s in data["sources"]] == ["unavailable", "ok"]
    parts = data["k_contributions"]
    assert len(parts) == 4 and {p["temperature_K"] for p in parts} == {0, 300}
    assert all(p["source_id"] == data["sources"][1]["source_id"] and p["delta_mu_eV"] == 0 for p in parts)
    assert len([c for c in data["checks"] if c["axis"] == "k_reconstruction"]) == 2
