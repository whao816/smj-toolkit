"""B2 / S03, S07. Collected synthetic spectra with actual B1 geometry receipts."""
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
import yaml

from smj.response import build_response
from smj.siesta.io import dump, read_json, sha
from test_contact_records import _aims, _siesta
from test_response import archive


def run(root, i=1, *, verdict="passed", partial=False, right=2.7, migrated=False,
        spin=False, mol="b", **electrode):
    tb = migrated
    (_siesta if tb else _aims)(root)
    stages = read_json(root / "state.json")["stages"]
    if not tb:
        # Add a carbon bonded to each sulfur, retain the original metal IDs.
        scf = root / "aims_scf"
        geom = scf / "geometry.in"
        geom.write_text(geom.read_text().replace("7.7 0", f"{5+right} 0") +
                        "atom 1.8 0 0 C\natom 3.2 0 0 C\n")
        meta = root / "electrode_build/electrode_metadata.json"
        stages["electrode_build"]["outputs_sha256"][meta.name] = sha(
            dump(meta, dict(read_json(meta), final_atom_count=12, library_cluster={"sha256": "e"*64})))
        control = scf / "control.in"
        control.write_text("xc pbe\nspecies Au\nspecies S\nspecies C\n")
        stages["aims_scf"]["inputs_sha256"] = {p.name: sha(p) for p in (geom, control)}
    else:
        stages.update(siesta_electrode=dict(status="collected"), transiesta_scf=dict(status="collected"))
    if not partial:
        stages["molecule_opt"] = dict(status="collected")
    energy = np.linspace(-1, 1, 401)
    signal = i * .05 + (.01 * i ** 2) * energy / 10
    if spin:
        signal = np.column_stack((signal, signal * .5))
    archive(root, "transiesta" if tb else "aitranss", energy=energy, values=signal,
            job=str(100 + i), verdict=verdict, protocol=mol * 64)
    state = read_json(root / "state.json")
    state["stages"].update(stages)
    dump(root / "state.json", state)
    spec = read_json(root / "run_spec.json")
    spec["molecule"] = {"sha256": mol * 64}
    spec["config"].update(
        molecule=dict(charge=0, multiplicity=1, method="pbe", basis="light", opt_engine="aims",
                      opt_functional="pbe", opt_basis="light"),
        electrode=dict(dict(pin_contact=False, element="Au", vdw=True, tip_direction="open_face",
                            source="library", library_cluster="model", strip_thiol_h=True), **electrode))
    spec["config"]["transport"].update(temperature=300., energy_window=[-1., .005, 1.], energy_window_unit="eV")
    dump(root / "run_spec.json", spec)
    return root


def write(path, plan):
    path.write_text(yaml.safe_dump(plan), encoding="utf-8")
    return path


def inputs(root, runs, **kwargs):
    doc = build_response(runs, **kwargs)
    dump(root / "response.json", doc)
    members = [dict(source_id=s["source_id"], value="E", member_id=Path(s["run_dir"]).name)
               for s in doc["sources"]]
    return dict(schema="smj.series-input.v1", response="response.json", axis="isomer",
                temperature_K=300, delta_mu_eV=0, contact_tolerance_A=.02, members=members)


def build(root, plan):
    from smj.series import build_series
    return build_series(write(root / "plan.yaml", plan))


def test_s03_all_eight_destinations_reconcile_and_order_is_irrelevant(workdir):
    plan = inputs(workdir, [
        run(workdir / "ref"), run(workdir / "copy"), run(workdir / "bad", 2),
        run(workdir / "partial", 3, partial=True), run(workdir / "failed", 4, verdict="failed", partial=True),
        run(workdir / "moved", 5, migrated=True), run(workdir / "different", 6, vdw=False)])
    plan["members"].append(dict(member_id="missing", run_dir="not-collected", value="Z"))
    plan["reference_source_id"] = next(m["source_id"] for m in plan["members"] if m["member_id"] == "ref")
    (workdir / "bad/aitranss_te/TE.dat").write_text("changed")
    data = build(workdir, plan)
    by_id = {r["member_id"]: r for r in data["rows"]}
    assert len(by_id) == 8
    assert data["summary"]["flow"] == dict(invalid=1, missing=1, failed=1, partial_chain=1, migrated=1,
                                            protocol_mismatch=1, duplicate=1, eligible=1)
    assert by_id["bad"]["destination"] == "invalid" and "hash_mismatch" in by_id["bad"]["reason_codes"]
    assert by_id["bad"]["G_over_G0"] is None
    assert by_id["failed"]["destination"] == "failed" and "partial_chain" in by_id["failed"]["reason_codes"]
    assert by_id["moved"]["destination"] == "migrated"
    assert by_id["missing"]["G_S"] is None
    assert by_id["different"]["destination"] == "protocol_mismatch"
    assert "electrode.vdw" in by_id["different"]["mismatch_fields"]
    assert data["groups"][0]["n"] == 1
    assert data["groups"][0]["G_over_G0"]["points"] == pytest.approx([.05])
    plan["members"].reverse()
    result = build(workdir, plan)
    for k in ("rows", "sources", "groups", "issues", "summary"):
        assert data[k] == result[k]


@pytest.mark.parametrize("n", [1, 2, 4, 5, 6])
def test_s03_small_samples(workdir, n):
    data = build(workdir, inputs(workdir, [run(workdir / str(i), i) for i in range(1, n+1)]))
    group, = data["groups"]
    stats = group["G_over_G0"]
    assert group["n"] == stats["n"] == n
    assert sorted(stats["points"]) == pytest.approx(np.arange(1, n+1) * .05)
    assert (stats["range"] is None) == (n == 1)
    if n > 1:
        assert stats["range"] == pytest.approx([.05, .05*n])
    if n < 5:
        assert stats["median"] is stats["q25"] is stats["q75"] is None
    else:
        assert [stats[k] for k in ("q25", "median", "q75")] == pytest.approx(
            [.05*(1+(n-1)*f) for f in (.25, .5, .75)])
        assert "linear" in data["parameters"]["quantile_method"]


def test_s07_marginals_do_not_invent_pairs_or_log_zero():
    from smj.series import distributions
    samples = [dict(member_id=str(i), source_id=str(i), G_over_G0=g, S_uV_per_K=s)
               for i, (g, s) in enumerate(((.01, None), (0., 4.), (None, 5.), (.1, 6.)))]
    d = distributions(samples)
    assert [d[k]["n"] for k in ("G_over_G0", "log10_G_over_G0", "S_uV_per_K", "G_S_joint",
                                "log_G_S_joint")] == [3, 2, 3, 2, 1]
    assert d["log10_G_over_G0"]["points"] == [-2., -1.]
    assert d["G_S_joint"]["points"] == [[0., 4.], [.1, 6.]]
    assert d["log_G_S_joint"]["member_ids"] == ["3"]


def test_s07_only_exact_condition_and_total(workdir):
    p = inputs(workdir, [run(workdir / "a", spin=True)], temperatures_k=[0, 300], delta_mu_ev=[0, .1])
    p["delta_mu_eV"] = .1
    doc = build(workdir, p)
    expected, = [r for r in read_json(workdir / "response.json")["rows"]
                 if r["temperature_K"] == 300 and r["delta_mu_eV"] == .1 and r["channel"] == "total"]
    group, = doc["groups"]
    assert group["G_S_joint"]["points"] == [[expected["G_over_G0"], expected["S_uV_per_K"]]]
    p["temperature_K"] = 0
    g, = build(workdir, p)["groups"]
    assert g["G_over_G0"]["n"] == 1 and g["S_uV_per_K"]["n"] == g["G_S_joint"]["n"] == 0
    p["temperature_K"] = 310
    unavailable = build(workdir, p)
    assert unavailable["rows"][0]["destination"] == "missing" and not unavailable["groups"]
    assert unavailable["sources"][0]["original_verdict"] == "passed"
    assert unavailable["rows"][0]["G_over_G0"] is None


def test_no_majority_or_implicit_reference_and_no_transitive_matching(workdir):
    p = inputs(workdir, [run(workdir / name, i, right=d) for i, (name, d) in enumerate(
        [("a", 2.7), ("b", 2.715), ("c", 2.73)], start=1)])
    assert len(build(workdir, p)["groups"]) == 3
    p["reference_source_id"] = p["members"][0]["source_id"]
    data = build(workdir, p)
    assert data["summary"]["flow"]["eligible"] == 2
    assert data["rows"][2]["destination"] == "protocol_mismatch"
    assert "right.nearest_distance_A" in data["rows"][2]["mismatch_fields"]
    p["members"][1]["anchor_ids"] = [3, 1]
    assert build(workdir, p)["rows"][1]["destination"] == "invalid"


def test_contact_axis_releases_only_named_field(workdir):
    p = inputs(workdir, [run(workdir / "a"), run(workdir / "b", 2, right=2.75),
                         run(workdir / "c", 3, vdw=False)])
    p.update(axis="contact", contact_variables=["right.nearest_distance_A"],
             reference_source_id=p["members"][0]["source_id"])
    doc = build(workdir, p)
    assert [r["destination"] for r in doc["rows"]] == ["eligible", "eligible", "protocol_mismatch"]


def test_identity_conflict_cannot_be_resolved_by_order_or_metadata(workdir):
    p = inputs(workdir, [run(workdir / "a"), run(workdir / "b")])
    p["members"][1]["value"] = "Z"
    doc = build(workdir, p)
    assert not doc["groups"]
    assert all(r["destination"] == "invalid" and "identity_conflict" in r["reason_codes"] for r in doc["rows"])


def test_distinct_isomer_hashes_ok_but_verdict_and_method_stratified(workdir):
    p = inputs(workdir, [run(workdir / "a"), run(workdir / "b", 2, mol="c"),
                         run(workdir / "c", 3, verdict=None), run(workdir / "d", 4, verdict="inconclusive"),
                         run(workdir / "e", 5, vdw=False)])
    p["members"][1]["value"] = "Z"
    doc = build(workdir, p)
    assert sorted(g["n"] for g in doc["groups"]) == [1, 1, 1, 2]
    assert {g["original_verdict"] for g in doc["groups"]} == {None, "inconclusive", "passed"}
    assert doc["rows"][0]["group_id"] == doc["rows"][1]["group_id"]
    other = deepcopy(p)
    other.update(axis="displacement")
    assert len(build(workdir, other)["groups"]) == 5


def test_unknown_protocol_is_never_an_equivalence_class(workdir):
    runs = [run(workdir / str(i), i) for i in (1, 2)]
    for root in runs:
        spec = read_json(root / "run_spec.json")
        del spec["config"]["molecule"]["charge"]
        dump(root / "run_spec.json", spec)
    doc = build(workdir, inputs(workdir, runs))
    assert not doc["groups"]
    assert all("molecule.charge" in r["mismatch_fields"] for r in doc["rows"])


def test_unknown_tolerance_or_control_receipt_blocks_pooling(workdir):
    root = run(workdir / "a")
    p = inputs(workdir, [root])
    p.pop("contact_tolerance_A")
    assert "contact_tolerance_A" in build(workdir, p)["rows"][0]["mismatch_fields"]
    p["contact_tolerance_A"] = 0
    (root / "aims_scf/control.in").write_text("xc changed\n")
    r, = build(workdir, p)["rows"]
    assert r["destination"] == "invalid" and "hash_mismatch" in r["reason_codes"]


def test_identical_spectra_with_inconsistent_controls_cannot_be_split_into_two_groups(workdir):
    p = inputs(workdir, [run(workdir / "a"), run(workdir / "b", vdw=False)])
    doc = build(workdir, p)
    assert doc["summary"]["flow"]["invalid"] == 2 and not doc["groups"]


def test_mixed_binding_of_same_archive_cannot_assign_a_second_g(workdir):
    p = inputs(workdir, [run(workdir / "one")])
    p["members"].append(dict(member_id="geometry", run_dir="one", value="Z"))
    doc = build(workdir, p)
    assert doc["rows"][0]["destination"] == "missing" and doc["rows"][0]["G_S"] is None
    assert doc["summary"]["flow"]["eligible"] == 1


def test_no_borrowing_of_archived_verdict_for_new_condition(workdir):
    p = inputs(workdir, [run(workdir / "a")], temperatures_k=[0, 300])
    p["temperature_K"] = 0
    doc = build(workdir, p)
    assert doc["rows"][0]["original_verdict"] == "passed"
    assert doc["groups"][0]["evidence_scope"] == "frozen_shift"


def test_failed_stage_still_visible_when_transport_missing(workdir):
    root = _aims(workdir / "a")
    state = read_json(root / "state.json")
    state["stages"]["aitranss_te"] = {"status": "failed"}
    dump(root / "state.json", state)
    p = dict(schema="smj.series-input.v1", temperature_K=300, delta_mu_eV=0, axis="isomer",
             members=[dict(run_dir="a", value="E")])
    row, = build(workdir, p)["rows"]
    assert row["destination"] == "missing"
    assert {"partial_chain", "stage_failed", "missing_response"} <= set(row["reason_codes"])


def test_same_source_repeated_in_plan_without_ids_is_deduplicated(workdir):
    p = inputs(workdir, [run(workdir / "a")])
    m, = p["members"]
    m.pop("member_id")
    p["members"].append(dict(m))
    doc = build(workdir, p)
    assert len({r["member_id"] for r in doc["rows"]}) == 2
    assert doc["summary"]["flow"]["duplicate"] == 1
    assert doc["summary"]["flow"]["eligible"] == 1


def test_invalid_reference_never_falls_back_to_majority(workdir):
    p = inputs(workdir, [run(workdir / "a", verdict="failed"), run(workdir / "b", 2), run(workdir / "c", 3)])
    p["reference_source_id"] = p["members"][0]["source_id"]
    result = build(workdir, p)
    assert not result["groups"]
    assert result["summary"]["flow"]["protocol_mismatch"] == 2


def test_no_comparison_with_non_matching_basis_or_sampling(workdir):
    roots = [run(workdir / str(i), i) for i in range(1, 4)]
    control = roots[1] / "aims_scf/control.in"
    control.write_text("xc pbe\nspecies Au\nspecies S\nspecies C\nextra_basis\n")
    state = read_json(roots[1] / "state.json")
    state["stages"]["aims_scf"]["inputs_sha256"]["control.in"] = sha(control)
    dump(roots[1] / "state.json", state)
    spec = read_json(roots[2] / "run_spec.json")
    spec["config"]["transport"]["energy_window"][1] = .002
    dump(roots[2] / "run_spec.json", spec)
    p = inputs(workdir, roots)
    p["reference_source_id"] = p["members"][0]["source_id"]
    data = build(workdir, p)
    assert [r["mismatch_fields"] for r in data["rows"]] == [[], ["scf.control_sha256"], ["transport.energy_window"]]


def test_invalid_geometry_receipt_preserves_origin_but_not_group_values(workdir):
    root = run(workdir / "a")
    p = inputs(workdir, [root])
    meta = root / "electrode_build/electrode_metadata.json"
    meta.write_text("{}")
    data = build(workdir, p)
    assert not data["groups"] and data["sources"][0]["original_verdict"] == "passed"
    row, = data["rows"]
    assert row["destination"] == "invalid" and "hash_mismatch" in row["reason_codes"]
    assert row["G_over_G0"] is row["S_uV_per_K"] is None


def test_isomer_axis_cannot_hide_change_of_element_counts(workdir):
    roots = [run(workdir / "a"), run(workdir / "b", 2, mol="c")]
    b = roots[1]
    geom = b / "aims_scf/geometry.in"
    geom.write_text(geom.read_text() + "atom 2.5 4 0 C\n")
    meta = b / "electrode_build/electrode_metadata.json"
    state = read_json(b / "state.json")
    state["stages"]["aims_scf"]["inputs_sha256"]["geometry.in"] = sha(geom)
    state["stages"]["electrode_build"]["outputs_sha256"][meta.name] = sha(
        dump(meta, dict(read_json(meta), final_atom_count=13)))
    dump(b / "state.json", state)
    p = inputs(workdir, roots)
    p["members"][1]["value"] = "Z"
    p["reference_source_id"] = p["members"][0]["source_id"]
    assert "molecule.elements" in build(workdir, p)["rows"][1]["mismatch_fields"]
    p["axis"] = "length"
    for i, m in enumerate(p["members"]):
        m["value"] = i + 1
    assert build(workdir, p)["summary"]["flow"]["eligible"] == 2
