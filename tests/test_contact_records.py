"""B1 / S02: evidence from two independently identified contact sides."""
from copy import deepcopy
import json

import pytest

from smj import cli
from smj.siesta.geometry import inspect_device
from smj.siesta.io import dump, read_json, sha
from test_contact_poses import cluster
from test_siesta_geometry import atoms, junction, protocol


def _aims(root):
    geom, meta = cluster(root / "electrode_build")
    (root / "aims_scf").mkdir()
    scf = root / "aims_scf/geometry.in"
    scf.write_text(geom.read_text().replace("7.6 0", "7.7 0"))
    (root / "aims_tip_relax").mkdir()
    summary = dump(root / "aims_tip_relax/input_summary.json", dict(
        left_anchor=1, right_anchor=2, contact_pinned=False, tip_element="Au",
        placement_distance_A=2.4, strip_thiol_h={"left_anchor_in": 1, "right_anchor_in": 3}))
    dump(root / "state.json", dict(stages={
        "electrode_build": dict(status="collected", outputs_sha256={meta.name: sha(meta)}),
        "aims_scf": dict(status="collected", inputs_sha256={"C:\\old\\geometry.in": sha(scf)}),
        "aims_tip_relax": dict(status="collected", job_id="18", inputs_sha256={summary.name: sha(summary)}),
    }))
    return root


def _siesta(root, *, fixed=False):
    stage = "siesta_junction_relax"
    folder = root / stage
    folder.mkdir(parents=True)
    lead, device = junction(protocol())
    final = deepcopy(device)
    # Only the right side moves, while both anchors remain in contact.
    i = device["contacts"]["right"]["anchor_id"] - 1
    final["positions"][i][0] += .53
    report = inspect_device(device, lead, atoms(final), final["cell"])
    assert report["contacts"]["right"]["final_site"] == "off-site"
    for name, doc in (("geometry", device), ("final_geometry", final), ("contacts", report)):
        dump(folder / (name + ".json"), doc)
    results = dict(geometry_converged=True)
    if fixed:
        results = dict(fixed_geometry={"target_relaxed": False}, reused_from="unread/external")
        dump(folder / "reuse.json", results)
    dump(root / "state.json", dict(backend="transiesta", stages={
        stage: dict(status="collected", job_id="72" if not fixed else None, results=results,
                    outputs_sha256={f.name: sha(f) for f in folder.iterdir()})}))
    return root


def _replace(root, relative, mutate, stage="siesta_junction_relax"):
    path = root / stage / relative
    data = read_json(path)
    mutate(data)
    state = read_json(root / "state.json")
    state["stages"][stage]["outputs_sha256"][relative] = sha(dump(path, data))
    dump(root / "state.json", state)


def _records(capsys, *paths, args=(), code=0):
    assert cli.main(["contacts", "compare", *map(str, paths), "--records-only", "--json", *args]) == code
    return json.loads(capsys.readouterr().out, parse_constant=pytest.fail)


def test_dual_sides_and_geometry_only_members_are_retained(workdir, capsys, monkeypatch):
    a, b = _aims(workdir / "a"), _siesta(workdir / "b")
    before = {f: sha(f) for d in (a, b) for f in d.rglob("*") if f.is_file()}
    for name in ("_load_config", "_make_runner"):
        monkeypatch.setattr(cli, name, lambda *a, **kw: pytest.fail("no current config or runner"))
    out, md = workdir / "contacts.json", workdir / "report.md"
    doc = _records(capsys, b, a, a, args=["--json-out", str(out), "--out", str(md)])
    assert doc == read_json(out) == _records(capsys, a, b)
    assert doc["schema"] == "smj.contact-records.v1" and doc["index_base"] == 1
    assert len(doc["rows"]) == len(doc["sources"]) == 2 and "groups" not in doc
    assert all(not s["transport_collected"] for s in doc["sources"])
    assert all(s["hash_status"] == "verified" for s in doc["sources"])
    assert all(s["source_id"] == r["source_id"] for s, r in zip(doc["sources"], doc["rows"]))
    assert all("G_over_G0" not in r for r in doc["rows"])
    aims, tb = doc["rows"]
    assert aims["geometry_kind"] == "cluster_scf"
    assert doc["sources"][0]["geometry_sha256"] == sha(a / "aims_scf/geometry.in")
    for side, i, mol_id, dist in (("left", 1, 1, 2.4), ("right", 2, 3, 2.7)):
        c = aims["sides"][side]
        assert (c["anchor_id"], c["original_anchor_id"], c["anchor_element"]) == (i, mol_id, "S")
        assert c["intended"]["distance_A"] == 2.4
        assert c["achieved"]["nearest_distance_A"] == pytest.approx(dist)
        assert c["achieved"]["nearest_metal_id"] == i + 2 and c["achieved"]["coordination"] == 1
        assert c["achieved"]["site"] is None and c["achieved"]["migrated"] is None
        assert c["constraints"]["pin_contact"] is False
    assert tb["geometry_kind"] == "relaxed" and tb["independently_relaxed"] is True
    assert tb["gap_A"] > 0 and tb["torsion_deg"] is None
    for side, device_id, orig, final in (("left", 46, 2, "top"), ("right", 48, 4, "off-site")):
        c = tb["sides"][side]
        assert c["anchor_id"] == device_id and c["original_anchor_id"] == orig
        assert c["intended"]["site"] == "top" and c["achieved"]["site"] == final
        assert c["achieved"]["migrated"] is (side == "right")
        assert c["constraints"]["anchor_fixed"] is False
    assert tb["sides"]["right"]["achieved"]["nearest_distance_A"] > 2.35
    assert "off-site" in md.read_text(encoding="utf-8")
    assert before == {f: sha(f) for d in (a, b) for f in d.rglob("*") if f.is_file()}


def test_fixed_and_unknown_do_not_imply_relaxed_or_zero(workdir, capsys):
    root = _siesta(workdir / "fixed", fixed=True)
    _replace(root, "contacts.json", lambda d: d["contacts"]["right"].pop("coordination"))
    row, = _records(capsys, root)["rows"]
    assert row["geometry_kind"] == "fixed_geometry" and row["independently_relaxed"] is False
    assert row["sides"]["right"]["achieved"]["coordination"] is None
    assert row["status"] == "partial"


def test_reused_geometry_ignores_unbound_stale_guess(workdir, capsys):
    root = _siesta(workdir / "reuse", fixed=True)
    state = read_json(root / "state.json")
    state["stages"]["siesta_junction_relax"]["outputs_sha256"].pop("geometry.json")
    dump(root / "state.json", state)
    stale = root / "siesta_junction_relax/geometry.json"
    dump(stale, {"contacts": {"left": {"site": "fcc"}}})
    result = _records(capsys, root)
    assert result["rows"][0]["sides"]["left"]["intended"]["site"] == "top"
    source, = result["sources"]
    assert source["intended_file"] == "siesta_junction_relax/final_geometry.json"
    assert source["hash_status"] == "verified"
    assert not any(f["path"] == "siesta_junction_relax/geometry.json" for f in source["files"])


def test_missing_contact_report_does_not_borrow_stale_result(workdir, capsys):
    root = _siesta(workdir / "no-contacts")
    (root / "siesta_junction_relax/contacts.json").unlink()
    (root / "junction_analyze").mkdir()
    dump(root / "junction_analyze/results.json", {"contacts": {"left": {"coordination": 13}}})
    doc = _records(capsys, root)
    row, = doc["rows"]
    assert row["sides"]["left"]["achieved"]["coordination"] is None
    assert row["status"] == "partial"
    assert "junction_analyze" not in str(doc["sources"][0]["files"])


def test_no_silent_protocol_substitution(workdir, capsys):
    root = _aims(workdir / "wrong-protocol")
    dump(root / "run_spec.json", {"protocol_sha256": "a" * 64})
    state = read_json(root / "state.json")
    state["stages"]["aims_scf"]["protocol_sha256"] = "b" * 64
    dump(root / "state.json", state)
    doc = _records(capsys, root, code=1)
    assert doc["issues"][0]["code"] == "identity_conflict"


def test_unsourced_metal_partition_is_not_a_verified_assignment(workdir, capsys):
    root = _aims(workdir / "legacy")
    for side in ("left", "right"):
        _replace(root, "electrode_metadata.json", lambda d: d.pop(side + "_electrode_indices"), "electrode_build")
    data = _records(capsys, root)
    row, = data["rows"]
    assert row["status"] == "partial" and "inferred_partition" in row["reason_codes"]
    assert row["sides"]["right"]["assignment"] == "anchor_axis"


def test_configuration_cannot_relabel_periodic_anchor(workdir, capsys):
    root = _siesta(workdir / "anchors")
    dump(root / "run_spec.json", {"config": {"electrode": {"left_anchor": "4", "right_anchor": "2"}}})
    doc = _records(capsys, root, code=1)
    assert doc["rows"][0]["status"] == "invalid"


def test_cluster_rejects_interchanged_surface_sets_even_with_correct_tips(workdir, capsys):
    root = _aims(workdir / "wrong-side")
    _replace(root, "electrode_metadata.json", lambda d: d.update(
        left_electrode_indices=[3, 8, 9, 10], right_electrode_indices=[4, 5, 6, 7]), "electrode_build")
    assert _records(capsys, root, code=1)["rows"][0]["status"] == "invalid"


def test_detached_has_zero_coordination_but_finite_geometric_distance(workdir, capsys):
    root = _siesta(workdir / "detached")
    stage = root / "siesta_junction_relax"
    device = read_json(stage / "geometry.json")
    lead, _ = junction(protocol())
    final = deepcopy(device)
    final["positions"][45][2] += 1.1
    report = inspect_device(device, lead, atoms(final), final["cell"])
    _replace(root, "contacts.json", lambda d: d.update(report))
    _replace(root, "final_geometry.json", lambda d: d.update(final))
    row, = _records(capsys, root)["rows"]
    left = row["sides"]["left"]["achieved"]
    assert left["coordination"] == 0 and left["site"] == "detached"
    assert left["nearest_distance_A"] == pytest.approx(3.45)
    assert row["contact_audit_passed"] is False


@pytest.mark.parametrize("case", ["anchor", "opposite", "overlap", "tip", "element", "mapping",
                                   "neighbor", "mismatch", "reused_index", "nan", "tamper"])
def test_contradictory_geometry_rejected_without_losing_other_member(workdir, capsys, case):
    ok = _aims(workdir / "valid")
    if case in ("anchor", "opposite", "overlap", "tip", "element"):
        bad = _aims(workdir / "bad")
        change = {"anchor": {"left_linker_index": 0}, "opposite": {"left_electrode_indices": [4, 8, 9, 10]},
                  "overlap": {"left_electrode_indices": [3, 5, 6, 7, 8]}, "tip": {"left_tip_index": 4},
                  "element": {"left_linker_index": 5}}[case]
        _replace(bad, "electrode_metadata.json", lambda d: d.update(change), "electrode_build")
    else:
        bad = _siesta(workdir / "bad")
        if case == "mapping":
            _replace(bad, "final_geometry.json", lambda d: d["mapping"]["original_to_device"].update({"2": 48}))
        elif case == "neighbor":
            _replace(bad, "contacts.json", lambda d: d["contacts"]["left"]["neighbors"][0].update(id=49))
        elif case == "mismatch":
            _replace(bad, "contacts.json", lambda d: d["contacts"]["left"]["neighbors"][0].update(distance_A=1.))
        elif case == "reused_index":
            _replace(bad, "contacts.json", lambda d: d["contacts"]["right"].update(anchor_id=46))
        elif case == "nan":
            _replace(bad, "final_geometry.json", lambda d: d.update(gap_A="nan"))
        else:
            (bad / "siesta_junction_relax/contacts.json").write_text("{}")
    data = _records(capsys, bad, ok, code=1)
    assert [r["status"] for r in data["rows"]] == ["invalid", "ok"]
    assert data["issues"] and data["issues"][0]["source_id"] == data["sources"][0]["source_id"]
    if case == "tamper":
        assert data["issues"][0]["code"] == "hash_mismatch"


def test_uncollected_or_missing_geometry_cannot_be_borrowed(workdir, capsys):
    root = _siesta(workdir / "partial")
    state = read_json(root / "state.json")
    state["stages"]["siesta_junction_relax"]["status"] = "pending"
    dump(root / "state.json", state)
    data = _records(capsys, root, workdir / "missing", code=1)
    assert all(row["status"] == "unavailable" and not row["sides"] for row in data["rows"])


def test_output_never_overwrites_or_writes_inside_input(workdir, capsys):
    root = _aims(workdir / "a")
    outside = workdir / "keep"
    outside.write_text("original")
    for dest in (root / "state.json", root / "new" / "out.json", outside):
        other = workdir / "not-written.md"
        reply = _records(capsys, root, args=["--out", str(other), "--json-out", str(dest)], code=1)
        assert reply["error"] and not other.exists()
    assert outside.read_text() == "original" and not (root / "new").exists()


def test_legacy_compare_never_misreads_an_aims_result_as_siesta(workdir, capsys):
    root = _aims(workdir / "a")
    (root / "junction_analyze").mkdir()
    dump(root / "junction_analyze/results.json", {"G_over_G0": .5})
    assert cli.main(["contacts", "compare", str(root), "--json"]) == 1
    assert "--records-only" in json.loads(capsys.readouterr().out)["error"]


def test_malformed_report_does_not_erase_an_independent_member(workdir, capsys):
    a = _siesta(workdir / "a")
    b = _aims(workdir / "b")
    _replace(a, "contacts.json", lambda report: report.update(passed="not a boolean"))
    data = _records(capsys, a, b, code=1)
    assert [r["status"] for r in data["rows"]] == ["invalid", "ok"]
