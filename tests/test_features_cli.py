"""C1 CLI, source binding and bundle safety."""
import csv
import json

import pytest

from smj import cli
from smj.response import build_response
from smj.siesta.io import dump, read_json, sha
from test_response import archive
from test_series import build, inputs, run
from test_siesta_report import comparison_files  # noqa: F401


def call(capsys, path, out, *options, rc=0):
    assert cli.main(["features", str(path), "--out", str(out), "--json", *options]) == rc
    response = json.loads(capsys.readouterr().out)
    assert response["ok"] == (rc == 0)
    return response


def snapshot(root):
    return {p.relative_to(root): sha(p) for p in root.rglob("*") if p.is_file()}


def test_readonly_repeat_csv_and_plot(workdir, capsys, monkeypatch):
    for name in ("_load_config", "_make_runner"):
        monkeypatch.setattr(cli, name, lambda *a: pytest.fail("not an offline command"))
    roots = [archive(workdir / "inputs" / str(i), job=str(i), verdict=v)
             for i, v in enumerate(["inconclusive", "failed", None])]
    doc = build_response(roots)
    path = dump(workdir / "response.json", doc)
    before = snapshot(workdir / "inputs")
    flags = ["--window-ev=-.5,.5", "--center-ev", "0", "--epsilon-ev", ".25",
             "--response-sha256", sha(path), "--strict"]
    out = workdir / "one"
    out.mkdir()
    result = call(capsys, path, out, *flags)
    assert result["schema"] == "smj.features.v1" and not list(out.glob("*.png"))
    assert result["sources"] == doc["sources"]
    assert result["summary"]["unique_spectra"] == 1
    assert result["checks"] == doc["checks"]
    assert result["parameters"]["response_sha256"] == sha(path)
    again = workdir / "two"
    call(capsys, path, again, *flags)
    assert snapshot(out) == snapshot(again)
    for key in ("extrema", "pairs", "windows", "rows"):
        with (out / f"{key}.csv").open(encoding="utf-8-sig", newline="") as f:
            records = list(csv.DictReader(f))
        assert len(records) == len(result[key])
        for item, row in zip(records, result[key]):
            for name, value in row.items():
                if value is None:
                    assert item[name] == ""
                elif type(value) is float:
                    assert float(item[name]) == value
    assert before == snapshot(workdir / "inputs")
    pytest.importorskip("matplotlib")
    plotted = workdir / "plot"
    call(capsys, path, plotted, *flags, "--plot")
    assert len(list(plotted.glob("*.png"))) == 3
    assert sha(plotted / "features.json") == sha(out / "features.json")
    assert before == snapshot(workdir / "inputs")


@pytest.mark.parametrize("args", [
    ["--window-ev=1,-1"], ["--window-ev=0,nan"], ["--window-ev=0"], ["--window-ev=-1,1,2"],
    ["--window-ev=-1,1", "--center-ev", "0"], ["--window-ev=-1,1", "--epsilon-ev", ".1"],
    ["--window-ev=-1,1", "--center-ev", "0", "--epsilon-ev", "0"],
    ["--window-ev=-1,1", "--center-ev", "nan", "--epsilon-ev", ".1"],
    ["--window-ev=-1,1", "--response-sha256", "f"*64],
])
def test_cli_validation(workdir, capsys, args):
    path = dump(workdir / "response.json", build_response([archive(workdir / "a")]))
    out = workdir / "out"
    assert "error" in call(capsys, path, out, *args, rc=1)
    assert not out.exists()


def test_partial_missing_and_no_reference(workdir, capsys):
    path = dump(workdir / "response.json", build_response([archive(workdir / "a"), workdir / "b"]))
    for strict in (False, True):
        out = workdir / str(strict)
        result = call(capsys, path, out, "--window-ev=-.5,.5", *(["--strict"] if strict else []), rc=int(strict))
        good, bad = result["rows"]
        assert good["A"] is None and good["asymmetry_status"] == "not_requested"
        assert bad["status"] == "unavailable" and bad["reason_codes"]
        assert read_json(out / "features.json")["issues"]


@pytest.mark.parametrize("fault", ["spectrum", "row", "reference", "check", "identity", "digest"])
def test_conflicts_keep_other_diagnostics(workdir, capsys, fault):
    roots = [archive(workdir / "a"), archive(workdir / "b", job="999"), workdir / "missing"]
    doc = build_response(roots)
    if fault == "spectrum":
        (roots[0] / "aitranss_te/TE.dat").write_text("changed\n")
    elif fault == "row":
        doc["rows"][0]["L0"] = .01
    elif fault == "reference":
        doc["sources"][0]["energy_reference"] = "unknown"
    elif fault == "check":
        doc["checks"][0]["status"] = "failed"
    elif fault == "identity":
        doc["sources"][0]["job_id"] = "999"
    else:
        doc["sources"][0]["spectrum_sha256"] = "f"*64
    path = dump(workdir / "response.json", doc)
    result = call(capsys, path, workdir / "out", "--window-ev=-.5,.5", "--center-ev=0", "--epsilon-ev=.1", rc=1)
    a, b, c = result["rows"]
    assert a["A"] is None and a["status"] == "invalid"
    assert b["A"] is not None and c["status"] == "unavailable"
    assert {i["source_id"] for i in result["issues"]} >= {a["source_id"], c["source_id"]}
    assert {r["source_id"] for r in result["windows"]} == {b["source_id"]}


def test_output_guard_and_mutation_before_publish(workdir, capsys, monkeypatch):
    from smj import features

    root = archive(workdir / "run")
    path = dump(workdir / "response.json", build_response([root]))
    for target in (root / "out", workdir, path):
        assert "--out" in call(capsys, path, target, "--window-ev=-1,1", rc=1)["error"]
    data = features.build_features(path, [(-1, 1)])
    original = features.dump

    def changed(*args):
        result = original(*args)
        path.write_text("{}")
        return result

    monkeypatch.setattr(features, "dump", changed)
    with pytest.raises(ValueError, match="hash_mismatch"):
        features.export(data, workdir / "new")
    assert not (workdir / "new").exists()


def test_series_constrains_members_point_and_channel(workdir, capsys):
    plan = inputs(workdir, [run(workdir / "a", spin=True), run(workdir / "b", 2, partial=True),
                            run(workdir / "c", 3)], temperatures_k=[200., 300.], delta_mu_ev=[0., .1])
    plan["members"].pop()
    series = build(workdir, plan)
    saved = dump(workdir / "series.json", series)
    path = workdir / "response.json"
    args = ["--window-ev=-1,1", "--series", str(saved)]
    result = call(capsys, path, workdir / "ok", *args)
    assert {m["destination"] for m in result["series_members"]} == {"eligible", "partial_chain"}
    window, = result["windows"]
    assert (window["temperature_K"], window["delta_mu_eV"], window["channel"]) == (300, 0, "total")
    assert result["parameters"]["series_sha256"] == sha(saved)
    assert result["rows"][0]["group_id"] == series["groups"][0]["group_id"]
    call(capsys, path, workdir / "strict", *args, "--strict", rc=1)
    series["rows"][1]["destination"] = "eligible"
    dump(saved, series)
    assert "error" in call(capsys, path, workdir / "forged", *args, rc=1)
    dump(saved, build(workdir, plan))
    path.write_bytes(path.read_bytes() + b"\n")
    assert "hash_mismatch" in call(capsys, path, workdir / "stale", *args, rc=1)["error"]


def test_lost_digest_and_tampered_duplicate_binding(workdir, capsys):
    doc = build_response([archive(workdir / str(i), job=str(i)) for i in range(3)])
    doc["sources"][0]["spectrum_sha256"] = None
    doc["sources"][1]["duplicate_of"] = "made-up"
    path = dump(workdir / "response.json", doc)
    result = call(capsys, path, workdir / "out", "--window-ev=-1,1", rc=1)
    assert [r["status"] for r in result["rows"]] == ["invalid", "invalid", "ok"]
    assert {"hash_mismatch", "identity_conflict"} <= {i["code"] for i in result["issues"]}


def test_strict_reports_undefined_comparison_and_empty_header(workdir, capsys):
    import numpy as np

    e = np.linspace(-1, 1, 401)
    root = archive(workdir / "x", energy=e, values=1-(e**2-.25)**2)
    path = dump(workdir / "response.json", build_response([root]))
    result = call(capsys, path, workdir / "out", "--window-ev=-1,1", "--strict", rc=1)
    assert any(i["code"] == "ambiguous_neighbors" for i in result["issues"])
    assert (workdir / "out/features.json").exists()
    out = workdir / "outside"
    call(capsys, path, out, "--window-ev=2,3", rc=1)
    assert "spacing_eV" in (out / "pairs.csv").read_text(encoding="utf-8-sig")
    assert "energy_eV" in (out / "extrema.csv").read_text(encoding="utf-8-sig")


def test_k_receipts_and_response_checks_are_replayed(workdir, capsys):
    from test_response_k import k_archive

    root = k_archive(workdir / "k", spin=True)
    doc = build_response([root], k_resolved=True)
    path = dump(workdir / "response.json", doc)
    result = call(capsys, path, workdir / "valid", "--window-ev=-1,1")
    assert [r["L0_fraction"] for r in result["windows"]] == [1., 1., 1.]
    doc["k_contributions"][0]["L0_weighted"] = 12
    dump(path, doc)
    result = call(capsys, path, workdir / "invalid", "--window-ev=-1,1", rc=1)
    assert result["rows"][0]["reason_codes"] == ["response_mismatch"]
    assert not result["windows"]


def test_requested_check_out_of_scope_is_not_passed(comparison_files, workdir, capsys):
    ref, _, checks = comparison_files
    doc = build_response([ref], temperatures_k=[250], checks=checks)
    path = dump(workdir / "response.json", doc)
    result = call(capsys, path, workdir / "out", "--window-ev=-.5,.5", "--strict", rc=1)
    assert result["windows"][0]["L0_fraction"] is not None
    assert not result["windows"][0]["check_flags"]
    assert any(i["code"] == "check_out_of_scope" for i in result["issues"])


def test_comparison_endpoint_changed_before_delivery(comparison_files, workdir):
    from smj import features

    ref, thin, checks = comparison_files
    path = dump(workdir / "response.json", build_response([ref], checks=checks))
    result = features.build_features(path, [(-.5, .5)])
    (thin / "tbtrans_te/transmission.tsv").write_text("changed")
    with pytest.raises(ValueError, match="hash_mismatch"):
        features.export(result, workdir / "out")
    assert not (workdir / "out").exists()
