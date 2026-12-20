"""B1 / S01: single-side, explicitly enumerated, non-executable geometry plans."""
import json
from pathlib import Path

import pytest
import yaml

from smj import cli
from smj.siesta.io import dump, sha
from test_siesta_contacts import _baseline


def cluster(folder):
    folder.mkdir(parents=True, exist_ok=True)
    # Junction axis along x. Tips 3, 4 are not candidates on the underlying surfaces.
    geom = folder / "geometry.in"
    geom.write_text("atom 0 0 0 S\natom 5 0 0 S\natom -2.4 0 0 Au\natom 7.6 0 0 Au\n"
                    "atom -5 0 0 Au\natom -5 2.8 0 Au\natom -5 1.4 2.42487 Au\n"
                    "atom 10 0 0 Au\natom 10 2.8 0 Au\natom 10 1.4 2.42487 Au\n", encoding="utf-8")
    meta = dump(folder / "electrode_metadata.json", dict(
        left_linker_index=1, right_linker_index=2, left_tip_index=3, right_tip_index=4,
        left_electrode_indices=[3, 5, 6, 7], right_electrode_indices=[4, 8, 9, 10],
        final_atom_count=10))
    return geom, meta


def inputs(root):
    root.mkdir(exist_ok=True)
    (root / "smj.yaml").write_text(
        "run: {name: example, mode: local}\nmolecule: {xyz: mol.xyz}\n"
        "transport: {backend: aitranss}\nelectrode: {left_anchor: S, right_anchor: S}\n")
    cluster(root)
    (root / "mol.xyz").write_text("4\nthiolate\nS 1 0 0\nC 2.8 0 0\nC 4.2 0 0\nS 6 0 0\n")
    return dict(schema="smj.poses-input.v1", electrode_geometry="geometry.in",
                electrode_metadata="electrode_metadata.json", molecule="mol.xyz", side="left",
                anchor_index=1, poses=[
                    dict(site="atop:5", distance_A=2.43, tilt_deg=0, azimuth_deg=0),
                    dict(site="bridge:5-6", distance_A=2.0, tilt_deg=10, azimuth_deg=60),
                    dict(site="hollow:5-6-7", distance_A=1.82, tilt_deg=12, azimuth_deg=120)])


def plan(capsys, root, out, data, *args, code=0):
    cmd = ["contacts", "plan", "-c", str(root / "smj.yaml"), "--out", str(out), "--json"]
    if data is not None:
        path = root / "poses.yaml"
        path.write_text(yaml.safe_dump(data), encoding="utf-8")
        cmd += ["--poses", str(path)]
    assert cli.main(cmd + list(args)) == code
    report = json.loads(capsys.readouterr().out)
    if code:
        assert not report["ok"] and report["error"]
    return report


def test_explicit_rows_stable_ids_and_one_side_only(workdir, capsys, monkeypatch):
    root = workdir / "src"
    data = inputs(root)
    monkeypatch.setattr(cli, "_make_runner", lambda *a, **kw: pytest.fail("no runner"))
    first, second = workdir / "one", workdir / "two"
    reply = plan(capsys, root, first, data)
    plan(capsys, root, second, data)
    assert list(first.iterdir()) == [first / "poses.json"]
    assert sha(first / "poses.json") == sha(second / "poses.json")
    doc = json.loads((first / "poses.json").read_bytes())
    assert doc["schema"] == "smj.poses.v1" and doc["side"] == "left" and doc["anchor_index"] == 1
    assert doc["candidates"] == reply["candidates"]
    items = doc["candidates"]
    assert len(items) == len({r["candidate_id"] for r in items}) == 3
    assert {r["pose"]["site"]["label"] for r in items} == {"atop:5", "bridge:5-6", "hollow:5-6-7"}
    for item in items:
        row = data["poses"][item["input_row"] - 1]
        assert all(row[key] == item["pose"][key] for key in ("distance_A", "tilt_deg", "azimuth_deg"))
        assert item["score"]["clashes"] == 0 and item["score"]["bond_ok"]
    assert all(sha(f["path"]) == f["sha256"] for f in doc["files"])
    data["poses"].reverse()
    other = plan(capsys, root, workdir / "three", data)
    assert [r["candidate_id"] for r in items] == [r["candidate_id"] for r in other["candidates"]]


def test_right_nonfirst_anchor_and_kind_only_returns_one_candidate(workdir, capsys):
    data = inputs(workdir)
    data.update(side="right", anchor_index=4, poses=[dict(data["poses"][0], site="atop")])
    reply = plan(capsys, workdir, workdir / "out", data)
    row, = reply["candidates"]
    assert row["pose"]["site"]["members"][0] in (8, 9, 10)
    assert row["pose"]["anchor_position"][0] == pytest.approx(10 - 2.43)
    assert row["score"]["min_separation_A"] == pytest.approx(2.43 + 1.8)


@pytest.mark.parametrize("bad", [
    "no_manifest", "missing_anchor", "out_of_range", "empty", "unsupported", "mixed", "wrong_side",
    "wrong_site", "wrong_metal", "bad_distance", "collision", "tilt", "nan", "cap", "omitted_azimuth",
    "thiol", "thioether", "duplicate", "unknown_field", "invalid_atom", "explicit_both", "opposite_anchor",
])
def test_refuse_bad_plan_without_partial_output(bad, workdir, capsys):
    data = inputs(workdir)
    row = data["poses"][-1]
    args = []
    if bad == "no_manifest":
        data = None
    elif bad == "missing_anchor":
        del data["anchor_index"]
    elif bad == "out_of_range":
        data["anchor_index"] = 0
    elif bad == "empty":
        data["poses"] = []
    elif bad == "unsupported":
        data["anchor_index"] = 2
    elif bad == "opposite_anchor":
        data["anchor_index"] = 4
    elif bad == "wrong_side":
        data["side"] = "both"
    elif bad == "wrong_site":
        row["site"] = "atop:8"
    elif bad == "wrong_metal":
        f = workdir / "geometry.in"
        f.write_text(f.read_text().replace("Au", "Ag"))
    elif bad == "bad_distance":
        row["distance_A"] = -1
    elif bad == "collision":
        row.update(site="atop:5", distance_A=2.9)
    elif bad == "tilt":
        row["tilt_deg"] = 135
    elif bad == "nan":
        row["azimuth_deg"] = float("nan")
    elif bad == "cap":
        args = ["--max-variants", "2"]
    elif bad == "omitted_azimuth":
        del row["azimuth_deg"]
    elif bad == "mixed":
        args = ["--motif", "flat", "--height", "2.4"]
    elif bad == "explicit_both":
        args = ["--side", "both"]
    elif bad in ("thiol", "thioether", "invalid_atom"):
        f = workdir / "mol.xyz"
        extra = {"thiol": "H 0 0 0", "thioether": "C -0.8 0 0", "invalid_atom": "S ? 0 0"}[bad]
        f.write_text(f.read_text().replace("4\n", "5\n", 1) + extra + "\n")
    elif bad == "duplicate":
        data["poses"].append(dict(row))
    elif bad == "unknown_field":
        row["angles"] = [0, 30]
    out = workdir / "out"
    plan(capsys, workdir, out, data, *args, code=1)
    assert not out.exists()


def test_plan_output_guard_and_siesta_cli_compatibility(workdir, capsys):
    data = inputs(workdir)
    out = workdir / "keep"
    out.mkdir()
    file = out / "poses.json"
    file.write_text("keep")
    plan(capsys, workdir, out, data, code=1)
    assert file.read_text() == "keep"
    _baseline(workdir)
    target = workdir / "test"
    plan(capsys, workdir, target, data, code=1)
    plan(capsys, workdir, target, None, "--motif", "flat", code=2)
    plan(capsys, workdir, target, None, "--motif", "flat", "--height", "0", code=1)
    assert not target.exists()
    result = plan(capsys, workdir, target, None, "--motif", "flat", "--height", "2.4")
    assert result["study"]["side"] == "both" and Path(result["manifest"]).name == "scan.json"


def test_clash_even_at_legal_anchor_distance(workdir, capsys):
    data = inputs(workdir)
    data["poses"] = data["poses"][:1]
    # The extra atom points towards the surface; the anchor itself is in band.
    path = workdir / "mol.xyz"
    path.write_text(path.read_text().replace("4\n", "5\n", 1) + "O -0.1 0 0\n")
    result = plan(capsys, workdir, workdir / "clash", data, code=1)
    assert "碰撞" in result["error"]


def test_pose_input_rejects_conflicting_molecule_and_repeated_keys(workdir, capsys):
    data = inputs(workdir)
    data["molecule"] = "other.xyz"
    (workdir / "other.xyz").write_text((workdir / "mol.xyz").read_text().replace("6 0 0", "7 0 0"))
    out = workdir / "out"
    plan(capsys, workdir, out, data, code=1)
    path = workdir / "poses.yaml"
    data["molecule"] = "mol.xyz"
    path.write_text(yaml.safe_dump(data) + "side: right\n")
    assert cli.main(["contacts", "plan", "-c", str(workdir / "smj.yaml"), "--poses", str(path),
                     "--out", str(out)]) == 1
    assert not out.exists()


def test_portable_example_not_a_scan_or_run(workdir, capsys):
    example = Path(__file__).resolve().parents[1] / "docs/examples/aims-poses"
    files = {f: sha(f) for f in example.iterdir() if f.is_file()}
    out = workdir / "portable"
    assert cli.main(["contacts", "plan", "-c", str(example / "smj.yaml"), "--poses", str(example / "poses.yaml"),
                     "--out", str(out), "--json"]) == 0
    doc = json.loads(capsys.readouterr().out)
    assert doc["scope"] == "single_side_initial_guess"
    assert [r["pose"]["site"]["kind"] for r in doc["candidates"]] == ["atop", "bridge", "hollow"]
    assert files == {f: sha(f) for f in example.iterdir() if f.is_file()}
    assert [f.name for f in out.iterdir()] == ["poses.json"]


def test_pose_refuses_another_surface_fingerprint(workdir, capsys):
    data = inputs(workdir)
    path = workdir / "electrode_metadata.json"
    dump(path, json.loads(path.read_bytes()) | {"surface_fingerprint": "f" * 64})
    out = workdir / "poses"
    reply = plan(capsys, workdir, out, data, code=1)
    assert "surface_fingerprint" in reply["error"] and not out.exists()
