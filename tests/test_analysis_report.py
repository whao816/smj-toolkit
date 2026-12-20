"""C3/F07: traceability, downgrade paths and output safety."""
from __future__ import annotations

import csv
import json

import numpy as np
import pytest
import yaml

from smj import cli
from smj import analysis_report as c3, features, series, c2, response
from smj.analysis_report import build_analysis_report
from smj.feature_tracking import build_tracking
from smj.features import build_features
from smj.response import build_response
from smj.siesta.io import dump, sha, read_json
from test_c2 import c2_input
from test_response import archive
from test_series import build, inputs, run
from test_series_analysis import path_plan, pair_plan, length_plan


def _manifest(workdir, **values):
    path = workdir / "c3.yaml"
    payload = {"schema": "smj.analysis-report-input.v1", **values}
    path.write_text(yaml.safe_dump(payload, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def test_finite_mu_report_and_previous_layout(workdir):
    doc = build_response([archive(workdir / "run")], delta_mu_ev=[.01])
    dump(workdir / "response.json", doc)
    plan = _manifest(workdir, response="response.json")
    out = workdir / "report"
    data = build_analysis_report(plan)
    c3.export(data, out)
    text = (out / "report.md").read_text(encoding="utf-8")
    assert "T(E_F) | T(μ)" in text and "温度 (K)" in text
    assert "S = −" in text and "ZTₑ" in text
    row = doc["rows"][0]
    assert f"{row['T_EF']:.10g} | {row['T_mu']:.10g}" in text
    # Existing v1 handoffs had no explicit rendering revision.
    data["parameters"].pop("render_revision")
    previous = workdir / "previous"
    c3.export(data, previous)
    assert "T(μ)" not in (previous / "report.md").read_text(encoding="utf-8")
    c3.verify_bundle(previous)


@pytest.mark.parametrize("name", ["response/response.csv", "claims.csv"])
def test_resummarized_csv_must_still_match_analysis(workdir, name):
    dump(workdir / "response.json", build_response([archive(workdir / "run")]))
    out = workdir / "report"
    c3.build_report(_manifest(workdir, response="response.json"), out=out)
    table = out / name
    table.write_bytes(table.read_bytes().splitlines(keepends=True)[0])
    manifest = read_json(out / "manifest.json")
    item = next(i for i in manifest["artifacts"] if i["path"] == name)
    item.update(bytes=table.stat().st_size, sha256=sha(table))
    dump(out / "manifest.json", manifest)
    with pytest.raises(ValueError, match="table_mismatch"):
        c3.verify_bundle(out)


def test_response_to_report_is_independent_and_traceable(workdir):
    run = archive(workdir / "run", job="104")
    response_path = dump(workdir / "response.json", build_response([run]))
    features_path = dump(
        workdir / "features.json",
        build_features(response_path, [(-.5, .5)], center_ev=0., epsilon_ev=.1),
    )
    manifest = _manifest(
        workdir,
        response="response.json",
        response_sha256=sha(response_path),
        features="features.json",
        features_sha256=sha(features_path),
    )
    old_report = run / "report.md"
    old_report.write_text("do not overwrite\n", encoding="utf-8")
    data = build_analysis_report(manifest)
    assert data["schema"] == "smj.analysis-report.v1"
    assert data["summary"]["status"] == "ok"
    assert any(item["claim_id"] == "response-thermoelectric" for item in data["claims"])
    out = workdir / "report"
    result = cli.main(["analysis-report", str(manifest), "--out", str(out), "--json", "--plot"])
    assert result == 0
    assert json.loads((out / "analysis.json").read_text(encoding="utf-8"))["schema"] == data["schema"]
    assert (out / "report.md").is_file()
    assert (out / "manifest.json").is_file()
    assert (out / "claims.csv").is_file()
    assert old_report.read_text(encoding="utf-8") == "do not overwrite\n"
    assert not (run / "manifest.json").exists()
    doc = read_json(out / "analysis.json")
    assert doc["figures"] and all(f["job_ids"] == ["104"] for f in doc["figures"])
    assert {x["evidence_level"] for x in doc["claims"]} == {"direct_observation"}
    assert not doc["capabilities"]["independent_support"]["available"]
    assert not doc["capabilities"]["finite_bias"]["available"]
    assert "104" in (out / "report.md").read_text(encoding="utf-8")
    assert doc["sections"]["response"]["rows"] == read_json(response_path)["rows"]
    _check_bundle(out)


def _check_bundle(out):
    doc = read_json(out / "analysis.json")
    manifest = read_json(out / "manifest.json")
    ids = {x["evidence_id"] for x in doc["evidence"]}
    assert len(ids) == len(doc["evidence"])
    assert {f["path"] for f in manifest["artifacts"]} == {
        p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file() and p.name != "manifest.json"}
    for item in manifest["artifacts"]:
        assert sha(out / item["path"]) == item["sha256"]
    for item in doc["claims"] + doc["figures"]:
        assert item["evidence_ids"] and set(item["evidence_ids"]) <= ids
    for f in doc["figures"]:
        assert f["parameters"] and f["source_ids"] and f["table_paths"]
        assert all((out / t).is_file() for t in f["table_paths"])
        assert (out / f["path"]).read_bytes().startswith(b"\x89PNG")
        assert {s["source_id"] for s in f["spectra"]} == set(f["source_ids"])
        assert all(sha(s["path"]) == s["sha256"] for s in f["spectra"])
    c3.verify_bundle(out)


def test_missing_spectrum_is_partial_and_never_zero_filled(workdir):
    run = archive(workdir / "run")
    response = build_response([run, workdir / "missing"])
    response_path = dump(workdir / "response.json", response)
    manifest = _manifest(workdir, response="response.json", response_sha256=sha(response_path))
    data = build_analysis_report(manifest)
    assert data["summary"]["status"] == "partial"
    assert any(item["source_id"] and item["status"] in {"partial", "unavailable"}
               for section in [data["sections"]["response"]]
               for item in section["sources"])
    assert any(item["path"] for item in data["missing_inputs"])
    assert [r["G_over_G0"] for r in data["sections"]["response"]["rows"]
            if r["status"] == "unavailable"] == [None]


def test_protocol_mismatch_is_preserved_without_cross_protocol_ratio(workdir):
    p = inputs(workdir, [run(workdir / "a"), run(workdir / "b", 2, vdw=False)])
    p["reference_source_id"] = p["members"][0]["source_id"]
    p["pair"] = dict(numerator="E", denominator="Z")
    for m, v in zip(p["members"], "EZ"):
        m.update(value=v, pair_id="switch")
    series.export(build(workdir, p), workdir / "b3")
    manifest = _manifest(workdir, response="response.json", series="b3/series.json")
    data = c3.build_report(manifest, out=workdir / "out", strict=True, plot=True)
    assert not data["ok"] and data["summary"]["status"] == "partial"
    claim = next(item for item in data["claims"] if item["claim_id"] == "series-protocol-mismatch")
    assert data["sections"]["series"]["summary"]["flow"]["protocol_mismatch"] == 1
    assert all(r["ratio"] is None for r in data["sections"]["series"]["pairs"])
    assert "electrode.vdw" in (workdir / "out/report.md").read_text(encoding="utf-8")
    assert all(len(f["source_ids"]) == 1 for f in data["figures"])
    assert "不生成跨协议 G 比值" in claim["claim"]
    assert not any("ratio" in item["claim"].lower() for item in data["claims"]
                   if item["evidence_level"] != "not_supported")
    doc = data["sections"]["series"]
    doc["summary"]["analysis"]["product"] = "unrecognized"
    with pytest.raises(ValueError, match="table_mismatch"):
        series._tables(workdir, doc)


def test_missing_orbital_matrix_keeps_transport_and_marks_pdos_unavailable(workdir):
    _, plan, _, root = c2_input(workdir, complete=False)
    c2.export_evidence(c2.build_evidence(plan), workdir / "c2")
    manifest = _manifest(workdir, response="response.json", evidence="c2/c2.json")
    data = c3.build_report(manifest, out=workdir / "out", strict=True)
    assert not data["ok"] and data["sections"]["evidence"]["spin"][0]["channel_count"] == 2
    assert len(data["sections"]["response"]["rows"]) == 3
    assert any(item["claim_id"] == "c2-transport" for item in data["claims"])
    pdos_claim = next(item for item in data["claims"] if item["claim_id"] == "c2-pdos-unavailable")
    assert pdos_claim["evidence_level"] == "not_supported"
    assert any(item["input_id"].startswith("pdos:") for item in data["missing_inputs"])
    assert "轨道贡献" in pdos_claim["claim"]
    assert not any(x["evidence_level"] == "independent_support" for x in data["claims"])
    _check_bundle(workdir / "out")


def test_c3_strict_writes_diagnostic_and_returns_one(workdir, capsys):
    manifest = _manifest(workdir, response="missing-response.json")
    out = workdir / "out"
    assert cli.main(["analysis-report", str(manifest), "--out", str(out), "--json", "--strict"]) == 1
    payload = json.loads(capsys.readouterr().out)
    assert not payload["ok"]
    assert payload["summary"]["status"] == "unavailable"
    assert (out / "analysis.json").exists()
    assert (out / "missing-inputs.csv").exists()
    assert not c3.successful(payload)


def geometry_bundle(root, *, gap=False):
    plan = path_plan(root, (0., .4, 1.1))
    runs = [root / m["member_id"] for m in plan["members"]]
    for i, path in enumerate(runs):
        te = path / "aitranss_te/TE.dat"
        grid = np.loadtxt(te)
        grid[:, 2] = .03 + (grid[:, 1] + .2 - .04*i)**2
        np.savetxt(te, grid)
        state = read_json(path / "state.json")
        stages = state["stages"]
        stages["aitranss_te"]["outputs_sha256"]["TE.dat"] = sha(te)
        receipts = stages["junction_analyze"]["inputs_sha256"]
        receipts.update({k: sha(te) for k in receipts if k.endswith("TE.dat")})
        dump(path / "state.json", state)
    if gap:
        plan["members"].pop(1)
    dump(root / "response.json", build_response(runs))
    sp = series.export(build(root, plan), root / "b3") / "series.json"
    fp = features.export(build_features(root / "response.json", [(-.5, .5)], series=sp),
                         root / "c1") / "features.json"
    dump(root / "tracking.json", build_tracking(fp, sp))
    return _manifest(root, response="response.json", series="b3/series.json",
                     features="c1/features.json", tracking="tracking.json")


@pytest.mark.parametrize("gap", [False, True])
def test_real_b3_coordinates_and_breaks(workdir, gap):
    plan = geometry_bundle(workdir, gap=gap)
    result = c3.build_report(plan, out=workdir / "out", plot=True, strict=True)
    assert result["ok"] != gap
    tracks = result["sections"]["tracking"]["tracks"]
    points = tracks[0]["points"]
    interpretations = [c for c in result["claims"] if c["evidence_level"] == "consistent_with_interpretation"]
    if gap:
        assert not interpretations and "frame_gap" in tracks[0]["break_reasons"]
        assert not any(f["kind"] == "structure-spectrum" for f in result["figures"])
    else:
        assert [p["coordinate"] for p in points] == pytest.approx([0, .4, 1.1])
        assert [p["energy_eV"] for p in points] == pytest.approx([-.2, -.16, -.12])
        assert interpretations and all(c["limitations"] for c in interpretations)
        fig, = [f for f in result["figures"] if f["kind"] == "structure-spectrum"]
        assert len(fig["source_ids"]) == 3 and len(fig["job_ids"]) == 3
        assert any(f["kind"] == "g-s" for f in result["figures"])
    _check_bundle(workdir / "out")


@pytest.mark.parametrize("fault", ["response", "features", "series", "tracking", "csv", "digest"])
def test_forged_upstream_rejected(workdir, fault, capsys):
    plan = geometry_bundle(workdir)
    if fault == "digest":
        plan = _manifest(workdir, response="response.json", response_sha256="a"*64)
    elif fault == "csv":
        path = workdir / "c1/windows.csv"
        path.write_bytes(path.read_bytes().replace(b"300", b"399"))
    else:
        path, key, field = {
            "features": ("c1/features.json", "curves", "transmission"),
            "series": ("b3/series.json", "structure", "coordinate"),
            "response": ("response.json", "rows", "G_over_G0"),
            "tracking": ("tracking.json", "tracks", "points")
        }[fault]
        doc = read_json(workdir / path)
        doc[key][0][field] = 999
        dump(workdir / path, doc)
    out = workdir / "forged"
    assert cli.main(["analysis-report", str(plan), "--out", str(out), "--json"]) == 1
    assert not json.loads(capsys.readouterr().out)["ok"]
    assert not out.exists()


def test_response_stale_missing_and_changed(workdir):
    roots = [archive(workdir / str(i), job=str(i)) for i in range(3)]
    response.export(build_response(roots), workdir / "a3")
    plan = _manifest(workdir, response="a3/response.json")
    (roots[0] / "aitranss_te/TE.dat").unlink()
    (roots[1] / "aitranss_te/TE.dat").write_text("changed")
    doc = c3.build_report(plan, out=workdir / "out")
    assert not doc["ok"] and doc["summary"]["status"] == "partial"
    rows = doc["sections"]["response"]["rows"]
    assert [r["status"] for r in rows] == ["unavailable", "invalid", "ok"]
    assert rows[0]["G_over_G0"] is rows[1]["G_over_G0"] is None
    assert any("TE.dat" in x["path"] for x in doc["missing_inputs"] if x["path"])
    assert {"missing_file", "hash_mismatch"} <= {i["code"] for i in doc["issues"]}


def test_immutable_inputs_and_output_verification(workdir, monkeypatch):
    root = archive(workdir / "input")
    rsp = dump(workdir / "response.json", build_response([root]))
    data = build_analysis_report(_manifest(workdir, response="response.json"))
    for out in (root / "x", workdir, rsp):
        with pytest.raises(ValueError, match="--out"):
            c3.export(data, out)
    out = c3.export(data, workdir / "ok", plot=True)
    for path in (out / "analysis.json", out / "claims.csv", next(out.rglob("*.png"))):
        original = path.read_bytes()
        path.write_bytes(original + b"x")
        with pytest.raises(ValueError, match="mismatch"):
            c3.verify_bundle(out)
        path.write_bytes(original)
    raw = root / "aitranss_te/TE.dat"
    original_dump = c3.dump

    def changed(*args):
        path = original_dump(*args)
        raw.write_text("changed")
        return path

    monkeypatch.setattr(c3, "dump", changed)
    with pytest.raises(ValueError, match="hash_mismatch"):
        c3.export(data, workdir / "new")
    assert not (workdir / "new").exists()


@pytest.mark.parametrize("make,product", [(pair_plan, "pairs"), (length_plan, "fits")])
def test_other_products_remain_grouped(workdir, make, product):
    series.export(build(workdir, make(workdir)), workdir / "b3")
    data = c3.build_report(_manifest(workdir, response="response.json", series="b3/series.json"),
                           out=workdir / "out", plot=True)
    assert data["sections"]["series"][product]
    assert all(len(f["source_ids"]) <= 2 for f in data["figures"] if product == "pairs")
    _check_bundle(workdir / "out")


def test_response_only_roundtrip_and_repeat(workdir, capsys, monkeypatch):
    for key in ("_make_runner", "_load_config"):
        monkeypatch.setattr(cli, key, lambda *a: pytest.fail("production code called"))
    roots = [archive(workdir / str(i), job=str(i), verdict=v) for i, v in
             enumerate(["inconclusive", "failed", None])]
    raw = build_response(roots, temperatures_k=[250., 300.], delta_mu_ev=[-.05, 0., .05])
    response.export(raw, workdir / "a3")
    plan = _manifest(workdir, response="a3/response.json")
    before = {p: sha(p) for p in workdir.rglob("*") if p.is_file()}
    for sub in ("one", "two"):
        out = workdir / sub
        out.mkdir()
        assert cli.main(["analysis-report", str(plan), "--out", str(out), "--json", "--strict"]) == 0
        reply = json.loads(capsys.readouterr().out)
        assert reply.pop("ok") and reply.pop("out") == str(out)
        assert reply == c3.verify_bundle(out)
        assert not reply["figures"]
        assert [s["original_verdict"] for s in reply["sources"]] == ["inconclusive", "failed", None]
        assert (out / "response/response.csv").read_bytes() == (workdir / "a3/response.csv").read_bytes()
        with (out / "response/response.csv").open(encoding="utf-8-sig", newline="") as stream:
            records = list(csv.DictReader(stream))
        assert len(records) == len(raw["rows"]) == 18
        for row, record in zip(raw["rows"], records):
            for key, value in row.items():
                if type(value) is float:
                    assert float(record[key]) == value
    assert sha(workdir / "one/manifest.json") == sha(workdir / "two/manifest.json")
    assert before == {p: sha(p) for p in before}


@pytest.mark.parametrize("tamper", ["upstream", "spin", "pdos", "cross_response", "schema"])
def test_c2_provenance_and_invalid_manifests(workdir, tamper, capsys):
    source, cfg, _, root = c2_input(workdir)
    ev = c2.build_evidence(cfg)
    if tamper == "spin":
        ev["spin"][0]["localized_spin_claim"] = "localized_antiparallel_supported"
    if tamper == "pdos":
        ev["pdos"][0]["sigma_eV"] = .05
    path = dump(workdir / "c2.json", ev)
    if tamper == "schema":
        path.write_text("[]")
    if tamper == "cross_response":
        source = dump(workdir / "other.json", build_response([archive(workdir / "other")]))
    plan = _manifest(workdir, response=source.name, evidence=path.name)
    if tamper == "upstream":
        doc = build_analysis_report(plan)
        (root / "aims_scf/mos.aims").write_text("stale")
        with pytest.raises(ValueError, match="hash_mismatch"):
            c3.export(doc, workdir / "out")
    else:
        assert cli.main(["analysis-report", str(plan), "--out", str(workdir / "out"), "--json"]) == 1
        assert "error" in json.loads(capsys.readouterr().out)
    assert not (workdir / "out").exists()


def test_complete_pdos_is_not_an_interference_claim(workdir):
    _, cfg, _, _ = c2_input(workdir)
    plan = read_json(cfg)
    plan["members"][0]["spin"] = False
    c2.export_evidence(c2.build_evidence(dump(cfg, plan)), workdir / "c2")
    result = c3.build_report(_manifest(workdir, response="response.json", evidence="c2/c2.json"),
                             out=workdir / "report", plot=True, strict=True)
    assert result["ok"]
    assert "evidence/pdos.csv" in result["figures"][0]["table_paths"]
    assert {c["evidence_level"] for c in result["claims"]} == {"direct_observation"}
    _check_bundle(workdir / "report")


def test_lost_orbitals_never_reuse_cached_projection(workdir):
    _, cfg, _, root = c2_input(workdir)
    c2.export_evidence(c2.build_evidence(cfg), workdir / "c2")
    (root / "aims_scf/mos.aims").unlink()
    result = c3.build_report(_manifest(workdir, response="response.json", evidence="c2/c2.json"),
                             out=workdir / "out", plot=True)
    assert result["ok"] and result["summary"]["status"] == "partial"
    assert result["sections"]["evidence"]["pdos"][0]["status"] == "unavailable"
    assert "evidence/pdos.csv" not in result["figures"][0]["table_paths"]


def test_no_state_preserves_archived_identity(workdir):
    root = archive(workdir / "x")
    rsp = build_response([root])
    dump(workdir / "response.json", rsp)
    (root / "state.json").unlink()
    data = c3.build_report(_manifest(workdir, response="response.json"), out=workdir / "out")
    assert not data["ok"] and data["summary"]["status"] == "unavailable"
    assert data["sources"][0]["source_id"] == rsp["sources"][0]["source_id"]
    assert data["sources"][0]["identity_status"] == "archived_only"


def test_new_segment_interrupts_tracking_and_never_joins_figures(workdir):
    plan = geometry_bundle(workdir)
    sp = workdir / "b3/series.json"
    fp = workdir / "c1/features.json"
    s = read_json(sp)
    s["structure"][1]["segment_id"] = 2
    dump(sp, s)
    with pytest.raises(ValueError, match="hash_mismatch"):
        build_tracking(fp, sp)
    f = read_json(fp)
    f["parameters"]["series_sha256"] = sha(sp)
    dump(fp, f)
    track, = build_tracking(fp, sp)["tracks"]
    assert track["break_reasons"] == ["segment_change"] and len(track["points"]) == 1
    with pytest.raises(ValueError, match="replay_mismatch"):
        build_analysis_report(plan)
