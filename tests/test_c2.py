"""C2 / F04–F05: evidence bundling without fetching or changing a run."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from smj.response import build_response
from smj.siesta.io import dump, read_json, sha
from test_pdos import EFERMI_HA, _basis, _mos
from test_response import archive


def _pdos_sidecar(root, energy, *, geometry_tag="same", complete=True):
    # Model one common absolute reference, not merely equal relative grids.
    primary = root / "aitranss_te/TE.dat"
    rows = np.loadtxt(primary)
    rows[:, 0] = EFERMI_HA + rows[:, 1] / 27.211386245988
    np.savetxt(primary, rows, header=f"bias = 0.000000 V efermi = {EFERMI_HA:.12f} H")
    state = read_json(root / "state.json")
    state["stages"]["aitranss_te"]["outputs_sha256"]["TE.dat"] = sha(primary)
    state["stages"]["junction_analyze"]["inputs_sha256"] = {"TE.dat": sha(primary)}
    dump(root / "state.json", state)
    scf = root / "aims_scf"
    scf.mkdir(exist_ok=True)
    (scf / "basis-indices.out").write_text(_basis(4, per_atom=1), encoding="utf-8")
    mos = _mos((-.2, .2), 4, per_atom=1)
    if not complete:
        mos = mos.splitlines()[0] + "\n" + mos.splitlines()[1] + "\n"
    (scf / "mos.aims").write_text(mos, encoding="utf-8")
    (scf / "geometry.in").write_text(
        "\n".join(f"atom {i} 0 0 {'C' if i < 2 else 'Au'}" for i in range(4)) + "\n",
        encoding="utf-8",
    )
    te = root / f"pdos-{geometry_tag}.dat"
    te.write_text(
        f"#bias = 0.000000 V efermi = {EFERMI_HA:.12f} H\n"
        "# energy[eV] T\n"
        + "".join(f"{EFERMI_HA + float(e)/27.211386245988:.12f} {float(e):.12f} 0.5\n"
                  for e in energy),
        encoding="utf-8",
    )
    return te


def c2_input(workdir, *, complete=True, mismatch=None):
    run = archive(workdir / "run", energy=np.linspace(-1, 1, 401),
                  values=np.column_stack((.6 + .1*np.linspace(-1, 1, 401),
                                          .2 - .1*np.linspace(-1, 1, 401))))
    te = _pdos_sidecar(run, np.linspace(-1, 1, 401), complete=complete,
                       geometry_tag="other" if mismatch == "geometry" else "same")
    if mismatch == "reference":
        lines = te.read_text(encoding="utf-8").splitlines()
        lines[2] = lines[2].replace(" -1.000000000000 ", " -0.999000000000 ")
        te.write_text("\n".join(lines) + "\n", encoding="utf-8")
    response = build_response([run])
    response_path = dump(workdir / "response.json", response)
    sid = response["sources"][0]["source_id"]
    manifest = {
        "schema": "smj.c2-input.v1",
        "response": "response.json",
        "response_sha256": sha(response_path),
        "members": [{
            "source_id": sid, "run_dir": str(run), "groups": "molecule=1-2,electrode=3-4",
            "pdos_te": str(te), "sigma_eV": .08, "spin": True,
        }],
    }
    if mismatch == "geometry":
        manifest["members"][0]["pdos_geometry_sha256"] = "f" * 64
    return response_path, dump(workdir / "c2.yaml.json", manifest), response, run


def test_f04_complete_pdos_same_axis_and_projection_metadata(workdir):
    from smj.c2 import build_evidence

    response, manifest, _, _ = c2_input(workdir)
    data = build_evidence(manifest)
    assert data["schema"] == "smj.c2.v1"
    row, = data["rows"]
    assert row["status"] == "partial"
    pdos, = data["pdos"]
    assert pdos["status"] == "ok"
    assert pdos["energy_reference"] == "E-E_F [eV]"
    assert pdos["sigma_eV"] == pytest.approx(.08)
    assert pdos["projection"]["normalization"] == "sum_c_squared_per_state"
    assert pdos["projection"]["overlap_matrix_correction"] is False
    assert np.asarray(pdos["grid_eV"]) == pytest.approx(np.linspace(-1, 1, 401))
    assert {group["name"] for group in pdos["groups"]} == {"molecule", "electrode"}
    assert data["spin"][0]["channel_count"] == 2
    assert data["spin"][0]["total_reconstruction"]["status"] == "passed"


@pytest.mark.parametrize("kind", ["missing", "reference", "geometry"])
def test_f04_incomplete_pdos_keeps_transport_and_reason(workdir, kind):
    from smj.c2 import build_evidence

    if kind == "missing":
        response, manifest, _, _ = c2_input(workdir, complete=False)
    else:
        response, manifest, _, _ = c2_input(workdir, mismatch=kind)
    data = build_evidence(manifest)
    assert data["rows"][0]["status"] == "partial"
    assert data["transport"][0]["status"] == "ok"
    assert data["pdos"][0]["status"] == "unavailable"
    assert any(issue["code"] in {
        "pdos_missing_vectors", "pdos_energy_reference_mismatch", "pdos_geometry_mismatch"
    } for issue in data["issues"])


def test_f05_spin_reconstruction_and_no_partition_inference(workdir):
    from smj.c2 import build_evidence

    response, manifest, _, run = c2_input(workdir)
    data = build_evidence(manifest)
    spin, = data["spin"]
    assert spin["channel_count"] == 2
    assert spin["total_reconstruction"]["status"] == "passed"
    assert spin["polarization"]["P_EF"] == pytest.approx(.5)
    assert spin["partition_status"] == "not_available"
    assert spin["localized_spin_claim"] is None
    assert any(i["code"] == "spin_partition_missing" for i in data["issues"])
    # Add a balanced local partition: net total is zero but local opposite moments exist.
    (run / "aims_scf/spin_partition.json").write_text(json.dumps({
        "total": 0.0, "atoms": 4,
        "atom_moments": [{"index": 1, "element": "C", "spin_moment": .25},
                         {"index": 2, "element": "C", "spin_moment": -.25},
                         {"index": 3, "element": "Au", "spin_moment": 0.0},
                         {"index": 4, "element": "Au", "spin_moment": 0.0}],
        "groups": {"molecule": {"atoms": [1, 2]}, "electrode": {"atoms": [3, 4]}},
    }), encoding="utf-8")
    data = build_evidence(manifest)
    assert data["spin"][0]["partition"]["localized_antiparallel"] is True
    assert data["spin"][0]["localized_spin_claim"] == "localized_antiparallel_supported"
    partition = run / "aims_scf/spin_partition.json"
    raw = read_json(partition)
    raw["atom_moments"][2]["element"] = "C"
    dump(partition, raw)
    assert build_evidence(manifest)["spin"][0]["localized_spin_claim"] is None


def test_f05_swapping_channels_flips_signed_polarization_only(workdir):
    from smj.c2 import build_evidence

    run1 = archive(workdir / "a", energy=np.linspace(-1, 1, 401),
                   values=np.column_stack((.8 + .1*np.linspace(-1, 1, 401),
                                           .2 - .1*np.linspace(-1, 1, 401))), job="a")
    run2 = archive(workdir / "b", energy=np.linspace(-1, 1, 401),
                   values=np.column_stack((.2 - .1*np.linspace(-1, 1, 401),
                                           .8 + .1*np.linspace(-1, 1, 401))), job="b")
    te1 = _pdos_sidecar(run1, np.linspace(-1, 1, 401))
    te2 = _pdos_sidecar(run2, np.linspace(-1, 1, 401))
    response = build_response([run1, run2])
    response_path = dump(workdir / "response.json", response)
    manifest = dump(workdir / "manifest.json", {
        "schema": "smj.c2-input.v1", "response": "response.json",
        "response_sha256": sha(response_path), "members": [
            {"source_id": response["sources"][0]["source_id"], "run_dir": str(run1),
             "groups": "molecule=1-2,electrode=3-4", "pdos_te": str(te1)},
            {"source_id": response["sources"][1]["source_id"], "run_dir": str(run2),
             "groups": "molecule=1-2,electrode=3-4", "pdos_te": str(te2)},
        ],
    })
    data = build_evidence(manifest)
    spins = sorted(data["spin"], key=lambda item: item["source_id"])
    assert spins[0]["polarization"]["P_EF"] == pytest.approx(-spins[1]["polarization"]["P_EF"])
    totals = sorted(
        next(row["G_over_G0"] for row in item["response_rows"] if row["channel"] == "total")
        for item in data["transport"]
    )
    assert totals[0] == pytest.approx(totals[1])
    assert all(item["total_reconstruction"]["status"] == "passed" for item in spins)


def test_f04_f05_output_is_atomic_and_readonly(workdir):
    from smj.c2 import build_evidence, export_evidence

    response, manifest, _, run = c2_input(workdir)
    before = {p.relative_to(run): sha(p) for p in run.rglob("*") if p.is_file()}
    data = build_evidence(manifest)
    out = export_evidence(data, workdir / "out", plot=True)
    assert {p.name for p in out.iterdir()} >= {"c2.json", "transport.csv", "pdos.csv", "spin.csv"}
    assert list(out.glob("evidence-*.png"))
    assert before == {p.relative_to(run): sha(p) for p in run.rglob("*") if p.is_file()}
    assert json.loads((out / "c2.json").read_text(encoding="utf-8")) == data
    (run / "aitranss_te/TE.dat").write_text("changed\n", encoding="utf-8")
    with pytest.raises(ValueError, match="hash_mismatch"):
        export_evidence(data, workdir / "changed")
    assert not (workdir / "changed").exists()
