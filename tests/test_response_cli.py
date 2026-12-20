"""Collected input only; CLI, evidence and publication boundaries for A2."""
import csv
import json
import os

import numpy as np
import pytest

from smj import cli
from smj.siesta.io import dump, read_json, sha
from test_response import archive
from test_siesta_report import comparison_files  # noqa: F401


def _call(capsys, runs, out, *options, code=0):
    args = ["response", *map(str, runs), "--out", str(out), "--json", *options]
    assert cli.main(args) == code
    stdout = capsys.readouterr().out
    return json.loads(stdout, parse_constant=lambda value: pytest.fail(value))


def _snapshot(*roots):
    return {f: sha(f) for root in roots for f in root.rglob("*") if f.is_file()}


def test_offline_exports_repeatable_and_read_only(workdir, capsys, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("response should not load a config or run stages")

    monkeypatch.setattr(cli, "_load_config", forbidden)
    monkeypatch.setattr(cli, "_make_runner", forbidden)
    a = archive(workdir / "a", verdict="failed", job="1")
    b = archive(workdir / "b", "transiesta", verdict="inconclusive", job="2")
    c = archive(workdir / "c", job="3")
    before = _snapshot(a, b, c)
    out = workdir / "out"
    out.mkdir()
    report = _call(capsys, [a, b, c, a], out, "--strict")
    second = workdir / "second"
    _call(capsys, [c, b, a], second)
    assert before == _snapshot(a, b, c)
    assert sorted(p.name for p in out.iterdir()) == ["response.csv", "response.json"]
    assert all(sha(f) == sha(second / f.name) for f in out.iterdir())
    saved = read_json(out / "response.json")
    assert saved["schema"] == "smj.response.v1" and report["rows"] == saved["rows"]
    assert [s["original_verdict"] for s in saved["sources"]] == ["failed", "inconclusive", None]
    assert len({s["source_id"] for s in saved["sources"]}) == len(saved["rows"]) == 3
    assert [s["duplicate_of"] for s in saved["sources"]] == [None, None, saved["sources"][0]["source_id"]]
    assert saved["summary"]["unique_spectra"] == 2
    with (out / "response.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 3
    for flat, row in zip(rows, saved["rows"]):
        assert flat["source_id"] == row["source_id"]
        for key in ("T_EF", "L1_eV", "G_S", "S_uV_per_K", "k_e_pW_per_K",
                    "power_factor_W_per_K2", "ZT_electronic"):
            assert float(flat[key]) == row[key]


def test_batch_partial_missing_and_strict(workdir, capsys):
    root = archive(workdir / "ok")
    missing = workdir / "missing"
    for i, options in enumerate(([], ["--strict"])):
        out = workdir / str(i)
        data = _call(capsys, [root, missing], out, *options, code=i)
        assert {r["status"] for r in data["rows"]} == {"ok", "unavailable"}
        assert "state.json" in str(data["issues"]) and not missing.exists()
        with (out / "response.csv").open(encoding="utf-8-sig") as file:
            row = next(r for r in csv.DictReader(file) if r["status"] == "unavailable")
            assert row["G_S"] == "" and row["reason_codes"]
    _call(capsys, [missing], workdir / "none", code=1)


@pytest.mark.parametrize("target", [
    "tbtrans_te/transmission.tsv", "tbtrans_te/spectrum.json", "junction_analyze/results.json",
    "duplicate_key", "analysis_input", "results_metadata",
])
def test_mixed_tamper_fails_even_without_strict(workdir, capsys, target):
    good = archive(workdir / "good")
    root = archive(workdir / "bad", "transiesta")
    path = root / "state.json"
    state = read_json(path)
    final = state["stages"]["junction_analyze"]
    if target == "duplicate_key":
        final["inputs_sha256"]["other/spectrum.json"] = sha(root / "tbtrans_te/spectrum.json")
    elif target == "analysis_input":
        final["inputs_sha256"] = {"transmission.tsv": "f" * 64}
    elif target == "results_metadata":
        result = root / "junction_analyze/results.json"
        dump(result, read_json(result) | {"spectrum_sha256": sha(root / "tbtrans_te/transmission.tsv")})
        final["outputs_sha256"]["results.json"] = sha(result)
    else:
        with (root / target).open("a") as stream:
            stream.write(" ")
    dump(path, state)
    data = _call(capsys, [root, good, workdir / "also-missing"], workdir / "out", code=1)
    assert {r["status"] for r in data["rows"]} == {"ok", "invalid", "unavailable"}
    row = next(r for r in data["rows"] if r["status"] == "invalid")
    assert row["G_S"] is None and "hash_mismatch" in row["reason_codes"]


def test_missing_digest_and_conflicting_identity(workdir, capsys):
    a = archive(workdir / "a")
    p = a / "state.json"
    s = read_json(p)
    s["stages"]["junction_analyze"]["inputs_sha256"].clear()
    dump(p, s)
    report = _call(capsys, [a], workdir / "incomplete", "--strict", code=1)
    assert report["sources"][0]["hash_status"] == "unverified"
    assert report["rows"][0]["status"] == "partial"
    b = archive(workdir / "b", protocol="b" * 64)
    data = _call(capsys, [a, b], workdir / "conflict", code=1)
    assert all("identity_conflict" in r["reason_codes"] and r["G_S"] is None for r in data["rows"])


def test_output_boundary_bad_manifest_and_arguments(workdir, capsys):
    root = archive(workdir / "run")
    keep = workdir / "keep"
    keep.mkdir()
    (keep / "old").write_text("unchanged")
    before = _snapshot(root, keep)
    for out in (root, root / "new", keep):
        assert _call(capsys, [root], out, code=1)["error"]
    assert _snapshot(root, keep) == before and not (root / "new").exists()
    invalid = workdir / "checks.yaml"
    invalid.write_text("checks: [passed]")
    assert _call(capsys, [root], workdir / "out", "--checks", str(invalid), code=1)["error"]
    assert not (workdir / "out").exists()
    with pytest.raises(SystemExit) as exc:
        cli.main(["response", str(root)])
    assert exc.value.code == 2


def test_plot_and_no_half_written_exports(workdir, capsys, monkeypatch):
    figure = pytest.importorskip("matplotlib.figure")
    root = archive(workdir / "a")
    _call(capsys, [root], workdir / "plotted", "--plot")
    assert (workdir / "plotted/response.png").read_bytes().startswith(b"\x89PNG")

    def fail(*args, **kwargs):
        raise OSError("no space")

    monkeypatch.setattr(figure.Figure, "savefig", fail)
    out = workdir / "interrupted"
    assert "no space" in _call(capsys, [root], out, "--plot", code=1)["error"]
    assert not out.exists()


def test_numerical_evidence_is_separate_from_saved_verdict(comparison_files, capsys):
    ref, thin, checks = comparison_files
    out = ref.parent / "out"
    data = _call(capsys, [ref, thin], out, "--checks", str(checks), "--strict", code=1)
    assert all(s["original_verdict"] == "inconclusive" for s in data["sources"])
    for source in data["sources"]:
        axes = {c["axis"]: c for c in data["checks"] if c["source_id"] == source["source_id"]}
        assert axes["thickness"]["status"] == "failed"
        assert axes["kconv"]["status"] == ("passed" if str(ref) == source["run_dir"] else "not_assessed")
        assert axes["thermal_window"]["status"] == "passed"
        assert axes["fermi_quadrature"]["metric"] == "G_over_G0"
        assert axes["higher_moments"]["status"] == "not_assessed"
    assert read_json(out / "response.json")["checks"] == data["checks"]
    with (out / "response.csv").open(encoding="utf-8-sig") as stream:
        assert all("thickness_failed" in row["check_flags"] for row in csv.DictReader(stream))


def test_narrow_window_is_diagnosed_from_grid_not_saved_claim(workdir, capsys):
    root = archive(workdir / "narrow", energy=np.linspace(-.01, .01, 41))
    report = _call(capsys, [root], workdir / "out", "--strict", code=1)
    assert any(c["axis"] == "thermal_window" and c["status"] == "failed" for c in report["checks"])


def test_output_refuses_link_into_run(workdir, capsys):
    root = archive(workdir / "run")
    link = workdir / "alias"
    if os.name == "nt":
        import _winapi
        _winapi.CreateJunction(str(root), str(link))
    else:
        link.symlink_to(root, target_is_directory=True)
    assert link.resolve() == root
    assert _call(capsys, [root], link / "new", code=1)["error"]
    assert not (root / "new").exists()


def test_bad_input_with_requested_checks_keeps_all_diagnostics(workdir, capsys):
    root = archive(workdir / "t", "transiesta")
    (root / "tbtrans_te/spectrum.json").write_text("{}")
    checks = workdir / "checks.yaml"
    checks.write_text("schema: smj.checks-input.v1\nchecks:\n"
                      "  - {axis: kconv, refined: t, file: t/kconv.json}\n")
    data = _call(capsys, [root, workdir / "missing"], workdir / "out", "--checks", str(checks), code=1)
    assert {r["status"] for r in data["rows"]} == {"invalid", "unavailable"}
    assert {i["code"] for i in data["issues"]} >= {"hash_mismatch", "missing_file"}
