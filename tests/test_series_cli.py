"""B2 offline delivery contract, including rejected or incomplete members."""
import csv
import json

import pytest

from smj import cli
from smj.siesta.io import dump, read_json, sha
from test_series import inputs, run, write


def compare(capsys, path, out, *options, code=0):
    assert cli.main(["series", "compare", str(path), "--out", str(out), "--json", *options]) == code
    return json.loads(capsys.readouterr().out, parse_constant=pytest.fail)


def test_read_only_partial_strict_and_reproducible_tables(workdir, capsys, monkeypatch):
    for name in ("_load_config", "_make_runner"):
        monkeypatch.setattr(cli, name, lambda *a, **k: pytest.fail("offline only"))
    root = workdir / "run"
    p = inputs(workdir, [run(root)])
    p["members"].append(dict(run_dir="absent", member_id="missing", value="Z"))
    path = write(workdir / "series.yaml", p)
    before = {f: sha(f) for f in workdir.rglob("*") if f.is_file()}
    a, b = workdir / "out", workdir / "strict"
    a.mkdir()
    normal = compare(capsys, path, a)
    strict = compare(capsys, path, b, "--strict", code=1)
    assert normal["ok"] and not strict["ok"]
    assert normal["schema"] == "smj.series.v1"
    assert normal["parameters"]["response_sha256"] == sha(workdir / "response.json")
    assert normal["rows"] == read_json(a / "series.json")["rows"] == strict["rows"]
    assert {f.name: sha(f) for f in a.iterdir()} == {f.name: sha(f) for f in b.iterdir()}
    assert {f.name for f in a.iterdir()} == {"members.csv", "groups.csv", "series.json"}
    with (a / "members.csv").open(encoding="utf-8-sig", newline="") as file:
        rows = list(csv.DictReader(file))
        assert len(rows) == 2 and rows[0]["G_over_G0"] == ""
        assert float(rows[1]["S_uV_per_K"]) == normal["rows"][1]["S_uV_per_K"]
    with (a / "groups.csv").open(encoding="utf-8-sig", newline="") as file:
        group, = csv.DictReader(file)
        assert group["G_S_joint_n"] == "1" and group["G_over_G0_median"] == ""
    for out in (root / "out", a):
        assert "--out" in compare(capsys, path, out, code=1)["error"]
    assert before == {f: sha(f) for f in before}
    assert not (root / "out").exists()


@pytest.mark.parametrize("change", ["row", "source", "checks", "duplicate", "spectrum", "pin"])
def test_stale_data_is_not_counted(workdir, capsys, change):
    p = inputs(workdir, [run(workdir / "a"), run(workdir / "b", 2)])
    response = workdir / "response.json"
    data = read_json(response)
    if change == "row":
        data["rows"][0]["G_over_G0"] = 2.
    elif change == "source":
        data["sources"][0]["original_verdict"] = "failed"
    elif change == "checks":
        data["checks"][0]["status"] = "failed"
    elif change == "duplicate":
        data["rows"].append(data["rows"][0])
    elif change == "spectrum":
        (workdir / "a/aitranss_te/TE.dat").write_text("wrong")
    else:
        p["response_sha256"] = "0"*64
    dump(response, data)
    out = workdir / "reject"
    result = compare(capsys, write(workdir / "plan.yaml", p), out, code=1)
    if change == "pin":
        assert "hash_mismatch" in result["error"] and not out.exists()
    else:
        assert result["rows"][0]["destination"] == "invalid" and result["rows"][0]["G_over_G0"] is None
        assert result["rows"][1]["destination"] == "eligible"
        assert result["summary"]["flow"]["eligible"] == 1


@pytest.mark.parametrize("patch", [dict(axis="other"), dict(axis="contact"),
                                   dict(axis="contact", contact_variables=["left.anchor_element"]),
                                   dict(temperature_K=True), dict(temperature_K=-1), dict(delta_mu_eV=float("inf")),
                                   dict(contact_tolerance_A=-.1), dict(members=[]), dict(unrecognized=3),
                                   dict(reference_source_id="not-present")])
def test_invalid_manifest(workdir, capsys, patch):
    p = inputs(workdir, [run(workdir / "run")])
    p.update(patch)
    out = workdir / "invalid"
    assert "error" in compare(capsys, write(workdir / "plan.yaml", p), out, code=1)
    assert not out.exists()


def test_plot_only_on_request_and_atomic_failure(workdir, capsys, monkeypatch):
    pytest.importorskip("matplotlib")
    from smj import series_plot
    p = inputs(workdir, [run(workdir / "a"), run(workdir / "b", 2, verdict=None)])
    path = write(workdir / "series.yaml", p)
    out = workdir / "ok"
    doc = compare(capsys, path, out, "--plot")
    assert (out / "distributions.png").read_bytes().startswith(b"\x89PNG")
    assert (out / "g-s.png").read_bytes().startswith(b"\x89PNG")
    for g in doc["groups"]:
        label = series_plot.label(g, "G_S_joint")
        assert "n=1" in label and g["backend"] in label and g["group_id"][:8] in label
    def fail(*args):
        raise OSError("plot failure")
    monkeypatch.setattr(series_plot, "plot_series", fail)
    target = workdir / "broken"
    assert "plot failure" in compare(capsys, path, target, "--plot", code=1)["error"]
    assert not target.exists()


def test_cli_rejects_duplicate_yaml_keys_and_all_missing_still_exports(workdir, capsys):
    plan = dict(schema="smj.series-input.v1", axis="length", temperature_K=300, delta_mu_eV=0,
                members=[dict(run_dir="missing", value=2)])
    path = write(workdir / "series.yaml", plan)
    result = compare(capsys, path, workdir / "absent", "--plot", code=1)
    assert result["summary"]["flow"]["missing"] == 1 and not result["groups"]
    assert (workdir / "absent/groups.csv").is_file() and not list((workdir / "absent").glob("*.png"))
    path.write_text(path.read_text(encoding="utf-8") + "axis: isomer\n", encoding="utf-8")
    assert "重复" in compare(capsys, path, workdir / "bad", code=1)["error"]


def test_export_detects_response_change_before_publishing(workdir):
    from smj.series import build_series, export
    p = inputs(workdir, [run(workdir / "a")])
    data = build_series(write(workdir / "series.yaml", p))
    (workdir / "response.json").write_text("{}")
    with pytest.raises(ValueError, match="hash_mismatch"):
        export(data, workdir / "stale")
    assert not (workdir / "stale").exists()
