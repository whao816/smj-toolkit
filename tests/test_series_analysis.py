"""B3 S04–S06: synthetic archived spectra and measured geometries."""
import csv
import math

import numpy as np
import pytest

from smj.series import successful
from smj.siesta.io import dump, read_json, sha
from test_series import build, inputs, run, write
from test_series_cli import compare


def sample(root, i, g, *, shift=0., angle=None, slope=None, **kwargs):
    run(root, i, **kwargs)
    state = read_json(root / "state.json")
    stages = state["stages"]
    file = root / "aitranss_te/TE.dat"
    data = np.loadtxt(file)
    # Distinct linear slopes distinguish spectra with the same L0.
    data[:, 2] = g * (1 + data[:, 1] * (i / 100 if slope is None else slope))
    np.savetxt(file, data)
    stages["aitranss_te"]["outputs_sha256"][file.name] = sha(file)
    receipts = stages["junction_analyze"]["inputs_sha256"]
    receipts.update({k: sha(file) for k in receipts if k.endswith(file.name)})
    geom = root / "aims_scf/geometry.in"
    lines = geom.read_text().splitlines()
    for j in (7, 8, 9):
        fields = lines[j].split()
        fields[1] = str(10 + shift)
        lines[j] = " ".join(fields)
    if angle is not None:
        # Virtual dihedral 1-11-12-2 about +x; keep both S-Au distances.
        a = math.radians(angle)
        lines[10] = "atom 1.6 -0.5 0 C"
        lines[11] = "atom 3.4 -0.5 0 C"
        for j in (1, 3):
            fields = lines[j].split()
            fields[2:4] = [str(.5*(math.cos(a)-1)), str(.5*math.sin(a))]
            lines[j] = " ".join(fields)
    geom.write_text("\n".join(lines) + "\n")
    stages["aims_scf"]["inputs_sha256"][geom.name] = sha(geom)
    dump(root / "state.json", state)
    return root


def pair_plan(root, values=(.01, .001, .001, .01), *, vary_method=False):
    paths = [sample(root / f"r{i}", i+1, g, right=2.7 if i < 2 else 2.8,
                    mol="b" if i % 2 == 0 else "c", vdw=not vary_method or i < 2)
             for i, g in enumerate(values)]
    plan = inputs(root, paths)
    plan["pair"] = dict(numerator="E", denominator="Z")
    for i, m in enumerate(plan["members"]):
        m.update(value="E" if i % 2 == 0 else "Z", pair_id="switch")
    return plan


def length_plan(root, lengths=(1, 2, 3), gs=None):
    if gs is None:
        gs = [math.exp(-2*l) for l in lengths]
    p = inputs(root, [sample(root / f"r{i}", i+1, g) for i, g in enumerate(gs)])
    p.update(axis="length", length_unit="nm", length_definition="backbone")
    for m, value in zip(p["members"], lengths):
        m.update(value=value)
    return p


def path_plan(root, positions=(0, 1, 2, 3), *, torsion=False):
    paths = [sample(root / f"r{i}", i+1, .05*(i+1), shift=0 if torsion else z,
                    angle=z if torsion else None, slope=.01*z if not torsion else None)
             for i, z in enumerate(positions)]
    p = inputs(root, paths)
    for i, m in enumerate(p["members"]):
        m.update(value=999-i, frame=i)
    if torsion:
        p.update(axis="torsion", torsion_atoms=[1, 11, 12, 2],
                 reference_source_id=p["members"][0]["source_id"])
    else:
        p.update(axis="displacement",
                 reference_planes=dict(left=[5, 6, 7], right=[8, 9, 10], normal=[1, 0, 0], reference_frame=0))
    return p


def test_s04_direction_and_inversion(workdir):
    p = pair_plan(workdir)
    data = build(workdir, p)
    pairs = sorted(data["pairs"], key=lambda r: r["numerator_member_id"])
    assert [x["ratio"] for x in pairs] == pytest.approx([10, .1])
    assert [x["delta_log10"] for x in pairs] == pytest.approx([1, -1])
    assert all(x["status"] == "ok" for x in pairs)
    summary, = data["pair_comparisons"]
    assert summary["conclusion"] == "contact_dependent"
    assert summary["numerator_log10_span"] == pytest.approx(1)
    assert "ratio" not in summary and successful(data, True)
    p["members"].reverse()
    p["pair"] = {"numerator": "Z", "denominator": "E"}
    inverse = build(workdir, p)
    for old, new in zip(data["pairs"], inverse["pairs"]):
        assert old["delta_log10"] == pytest.approx(-new["delta_log10"])
        assert old["ratio"] * new["ratio"] == pytest.approx(1)


def test_s04_inversions_across_methods_do_not_imply_contact_dependence(workdir):
    doc = build(workdir, pair_plan(workdir, vary_method=True))
    assert len(doc["pairs"]) == len(doc["pair_comparisons"]) == 2
    assert all(x["conclusion"] == "single_layer" for x in doc["pair_comparisons"])


@pytest.mark.parametrize("case", ["missing", "duplicate", "temperature", "pair_id", "anchor", "zero", "floor"])
def test_s04_refuses_ambiguous_and_unresolved_pairs(workdir, case):
    p = pair_plan(workdir, [.01, {"zero": 0., "floor": 1.e-18}.get(case, .001)])
    if case == "missing":
        p["members"].pop()
    elif case == "duplicate":
        p["members"].append(dict(p["members"][1], member_id="other"))
    elif case == "temperature":
        doc = read_json(workdir / "response.json")
        doc["rows"][1]["temperature_K"] = 200
        dump(workdir / "response.json", doc)
    elif case == "pair_id":
        p["members"][0]["pair_id"] = "different"
    elif case == "anchor":
        p["members"][1]["anchor_ids"] = [3, 1]
    result = build(workdir, p)
    assert result["pairs"] and not result["pair_comparisons"]
    assert all(x["ratio"] is x["delta_log10"] is None and x["reason_codes"] for x in result["pairs"])
    assert not successful(result, strict=True)


def test_s05_natural_log_and_dimensions(workdir):
    p = length_plan(workdir)
    fit, = build(workdir, p)["fits"]
    assert fit["status"] == "ok" and fit["beta"] == pytest.approx(2)
    assert fit["beta_per_nm"] == pytest.approx(2) and fit["beta_per_A"] == pytest.approx(.2)
    assert fit["intercept"] == pytest.approx(0, abs=1e-8)
    assert fit["dof"] == 1 and fit["low_dof"]
    assert [fit["length_min"], fit["length_max"]] == [1, 3]
    assert [v["residual"] for v in fit["points"]] == pytest.approx([0]*3, abs=1e-10)
    p["length_unit"] = "Å"
    for m in p["members"]:
        m["value"] *= 10
    f, = build(workdir, p)["fits"]
    assert f["beta"] == pytest.approx(.2) and f["beta_per_nm"] == pytest.approx(2.)
    p["length_unit"] = "repeat"
    f, = build(workdir, p)["fits"]
    assert f["beta_unit"] == "repeat^-1" and f["beta_per_nm"] is f["beta_per_A"] is None


def test_s05_repeat_lengths_equal_weight_of_log_means(workdir):
    p = length_plan(workdir, (1, 1, 2, 3, 4), np.exp([-1., -3., -4., -6., -9.]))
    p["members"].reverse()
    f, = build(workdir, p)["fits"]
    assert (f["n"], f["n_lengths"], f["dof"]) == (5, 4, 2)
    assert f["points"][0]["n"] == 2 and f["points"][0]["mean_ln_G"] == pytest.approx(-2)
    assert f["beta"] == pytest.approx(2.3)
    assert f["intercept"] == pytest.approx(.5)


def test_s05_too_few_lengths_after_exclusion(workdir):
    p = length_plan(workdir, (1, 2, 3, 4), [.1, .01, 0, 1e-19])
    data = build(workdir, p)
    f, = data["fits"]
    assert f["beta"] is None and f["n_lengths"] == 2
    assert "insufficient_lengths" in f["reason_codes"]
    assert {x["member_id"] for x in f["excluded"]} == {"r2", "r3"}
    assert not successful(data, True)


@pytest.mark.parametrize("case", ["mixed", "unit", "definition", "noninteger", "negative", "other_axis",
                                   "same_direction", "bad_frame", "planes", "atoms"])
def test_invalid_analysis_manifests(workdir, case):
    p = length_plan(workdir)
    if case == "mixed":
        p["members"][1]["length_definition"] = "unrelated"
    elif case == "unit":
        p["length_unit"] = "eV"
    elif case == "definition":
        p.pop("length_definition")
    elif case == "noninteger":
        p["length_unit"] = "repeat"
        p["members"][0]["value"] = 1.5
    elif case == "negative":
        p["members"][1]["value"] = -2
    elif case == "other_axis":
        p["pair"] = dict(numerator="E", denominator="Z")
    else:
        p.pop("length_definition")
        p.pop("length_unit")
        for m in p["members"]:
            m["frame"] = 0
        if case == "same_direction":
            for m in p["members"]:
                del m["frame"]
                m["pair_id"] = "p"
            p.update(axis="isomer", pair=dict(numerator="E", denominator="E"))
        else:
            if case != "bad_frame":
                for i, m in enumerate(p["members"]):
                    m["frame"] = i
            p.update(axis="torsion", torsion_atoms=[1, 1, 2, 3] if case == "atoms" else [1, 2, 11, 12])
            if case == "planes":
                del p["torsion_atoms"]
                p.update(axis="displacement", reference_planes=dict(left=[1, 2, 3], right=[4, 5, 6],
                                                                     normal=[0, 0, 0], reference_frame=0))
    with pytest.raises(ValueError):
        build(workdir, p)


def test_s06_displacement_from_planes_not_labels(workdir):
    p = path_plan(workdir, (0, .4, 1.1, 2.))
    p["members"].reverse()
    doc = build(workdir, p)
    path = doc["structure"]
    assert [r["coordinate"] for r in path] == pytest.approx([0, .4, 1.1, 2])
    assert [r["frame"] for r in path] == list(range(4))
    assert all(r["coordinate_unit"] == "angstrom" for r in path)
    assert path[0]["dS_dx"] is None
    expected = -1e6 / 300 * (math.pi * 8.617333262e-5 * 300)**2 / 3 * .01
    assert [r["dS_dx"] for r in path[1:]] == pytest.approx([expected]*3, rel=1e-6)
    assert path[1]["dG_over_G0_dx"] == pytest.approx(.125)
    assert all(r["segment_id"] == 1 for r in path) and successful(doc, True)


@pytest.mark.parametrize("case", ["missing", "gap", "migrated", "return", "flat", "different_group"])
def test_s06_no_derivatives_across_breaks(workdir, case):
    pos = {"return": [0, 1, .5, .25], "flat": [0, 1, 1, 2]}.get(case, [0, 1, 2, 3])
    p = path_plan(workdir, pos)
    if case == "missing":
        p["members"][1]["source_id"] = "missing"
    elif case == "gap":
        del p["members"][1]
    elif case == "migrated":
        moved = run(workdir / "moved", 6, migrated=True)
        p["members"][1] = dict(member_id="r1", run_dir=str(moved), frame=1, value=1)
    elif case == "different_group":
        p["members"][1]["anchor_ids"] = [1, 3]
    doc = build(workdir, p)
    frames = {v["frame"]: v for v in doc["structure"]}
    assert frames[2]["dS_dx"] is frames[2]["dG_over_G0_dx"] is None
    assert frames[2]["segment_id"] != frames[0]["segment_id"]
    assert frames[3]["dS_dx"] is not None
    if case in ("missing", "migrated"):
        assert frames[1]["segment_id"] is None
    if case == "return":
        assert "direction_reversal" in frames[2]["reason_codes"]


def test_s06_torsion_and_non_molecule_atom(workdir):
    p = path_plan(workdir, (10, 20, 30), torsion=True)
    data = build(workdir, p)
    assert [r["coordinate"] for r in data["structure"]] == pytest.approx([10, 20, 30])
    assert data["structure"][2]["dG_over_G0_dx"] == pytest.approx(.005)
    assert data["structure"][2]["coordinate_unit"] == "degree"
    p["torsion_atoms"] = [1, 3, 12, 2]
    assert all(r["coordinate"] is None for r in build(workdir, p)["structure"])


@pytest.mark.parametrize("mode,table", [("pair", "pairs"), ("length", "fits"), ("torsion", "structure")])
def test_b3_cli_plots_csv_and_reproducibility(workdir, capsys, mode, table):
    pytest.importorskip("matplotlib")
    p = (pair_plan(workdir) if mode == "pair" else length_plan(workdir) if mode == "length"
         else path_plan(workdir, (2, 8, 14), torsion=True))
    path = write(workdir / "analysis.yaml", p)
    out = workdir / "out"
    data = compare(capsys, path, out, "--plot", "--strict")
    assert data[table] == read_json(out / "series.json")[table]
    assert (out / (table + ".png")).read_bytes().startswith(b"\x89PNG")
    with (out / (table+".csv")).open(encoding="utf-8-sig", newline="") as stream:
        records = list(csv.DictReader(stream))
    assert len(records) == len(data[table])
    field = {"pair": "delta_log10", "length": "beta", "torsion": "coordinate"}[mode]
    assert float(records[0][field]) == data[table][0][field]
    p["members"].reverse()
    repeat = compare(capsys, write(path, p), workdir / "again", "--strict")
    assert repeat[table] == data[table]


def test_strict_writes_diagnostics_even_with_no_valid_pair(workdir, capsys):
    p = pair_plan(workdir, (.01,))
    out = workdir / "out"
    d = compare(capsys, write(workdir / "p.yaml", p), out, "--strict", code=1)
    assert (out / "pairs.csv").is_file() and d["pairs"][0]["ratio"] is None
    assert "missing_denominator" in d["pairs"][0]["reason_codes"]


def test_two_eligible_endpoints_from_different_groups_not_a_pair(workdir):
    p = pair_plan(workdir)
    p["members"] = [p["members"][0], p["members"][3]]
    data = build(workdir, p)
    assert data["summary"]["flow"]["eligible"] == 2
    assert all(x["ratio"] is None for x in data["pairs"])
    assert data["summary"]["analysis"]["conclusion"] == "not_comparable"


def test_s06_repeat_wrap_and_omitted_frames(workdir):
    p = path_plan(workdir, (160, 170, -170, -160), torsion=True)
    d = build(workdir, p)
    points = d["structure"]
    assert points[2]["reason_codes"] == ["angular_wrap"]
    assert points[2]["dS_dx"] is None and points[3]["dS_dx"] is not None
    del p["members"][1]
    assert not successful(build(workdir, p), True)


def test_s06_actual_layer_change_not_displacement(workdir):
    """Even identical group labels cannot override a changed final device layout."""
    from smj.series_structure import structure
    from test_siesta_geometry import junction, protocol
    sources, rows = [], []
    for i, layers in enumerate((5, 6)):
        cfg = protocol()
        cfg["electrode"]["slab_layers"] = layers
        _, device = junction(cfg)
        folder = workdir / str(i) / "siesta_junction_relax"
        folder.mkdir(parents=True)
        path = dump(folder / "final_geometry.json", device)
        sources.append(dict(source_id=str(i), backend="transiesta", run_dir=str(folder.parent),
                            contact={"sides": device["contacts"]}))
        rows.append(dict(member_id=str(i), source_id=str(i), frame=i, group_id="same",
                         destination="eligible", value=i, geometry_sha256=sha(path), G_over_G0=.1, S_uV_per_K=2))
        if i == 0:
            planes = {s: device["contacts"][s]["layer_ids"][0] for s in ("left", "right")}
    ref = dict(planes, normal=[0, 0, 1], reference_frame=0)
    a, b = structure(dict(parameters={"reference_planes": ref}, sources=sources, rows=rows, units={}))
    assert a["coordinate"] == 0 and b["coordinate"] is b["dS_dx"] is None
    assert b["reason_codes"]


def test_s06_unusable_reference_plane_and_zero_step(workdir):
    p = path_plan(workdir, (0, 1, 1, 2))
    p["reference_planes"]["left"] = [1, 2, 3]
    doc = build(workdir, p)
    assert all(x["coordinate"] is None and "invalid_coordinate" in x["reason_codes"] for x in doc["structure"])
    assert not successful(doc, True)
