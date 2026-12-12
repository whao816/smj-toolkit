"""P1-1：有限簇 vs 半无限电极的只读对比。"""
from __future__ import annotations

import json
import math

from smj.cli import main
from smj.electrode_compare import compare, load_run, render_markdown

SHA = "a" * 64


def _write_run(workdir, name, backend, conductance, *, molecule_sha=SHA,
               anchors=("N", "N"), window=None, unit=None,
               protocol_sha="p" * 64, contact=True):
    run = workdir / name
    analysis = run / "junction_analyze"
    analysis.mkdir(parents=True)
    if window is None:
        window = ([-0.21, 0.0002, -0.17] if backend == "aims"
                  else [-1.0, 0.005, 1.0])
    transport = {"temperature": 300.0, "energy_window": window}
    if unit:
        transport["energy_window_unit"] = unit
    electrode = {"left_anchor": anchors[0], "right_anchor": anchors[1],
                 "vdw": True, "library_cluster": "cluster37"}
    if backend == "transiesta":
        electrode["library_cluster"] = None
    spec = {
        "schema": "smj.run_spec.v1",
        "protocol_sha256": protocol_sha,
        "molecule": {"sha256": molecule_sha},
        "config": {
            "molecule": ({"opt_functional": "pbe", "opt_basis": "light"}
                         if backend == "aims" else {}),
            "electrode": electrode,
            "transport": transport,
            "siesta": ({"electrode": {"in_plane": [3, 3], "principal_layers": 6,
                                      "slab_layers": 8},
                        "tbtrans_kgrid": [5, 5, 1]}
                       if backend == "transiesta" else {}),
        },
    }
    (run / "run_spec.json").write_text(json.dumps(spec), encoding="utf-8")
    results = {"G_over_G0": conductance, "backend": backend,
               "physical_verdict": "inconclusive", "temperature_K": 300.0}
    if backend == "aims":
        results = {"L0": conductance, "temperature_K": 300.0,
                   "S_uV_per_K": -24.6, "ZT_electronic": 0.02}
    if contact:
        results["contacts"] = {"contacts": {
            "left": {"motif": "flat", "final_site": "top"},
            "right": {"motif": "flat", "final_site": "top"}}}
    (analysis / "results.json").write_text(json.dumps(results), encoding="utf-8")
    return run


def test_load_run_accepts_directory_and_results_json(workdir):
    run = _write_run(workdir, "finite", "aims", 0.001)
    loaded = load_run(run)
    again = load_run(run / "junction_analyze" / "results.json")
    assert loaded["results"]["G_over_G0"] == 0.001
    assert again["results"]["G_over_G0"] == loaded["results"]["G_over_G0"]
    assert loaded["protocol"]["backend"] == "aims"

    flat = workdir / "flat-run"
    flat.mkdir()
    (flat / "results.json").write_text(
        json.dumps({"G_over_G0": 0.003, "backend": "transiesta"}), encoding="utf-8")
    assert load_run(flat / "results.json")["results"]["G_over_G0"] == 0.003


def test_compare_aims_vs_transiesta_is_qualitative(workdir):
    finite = _write_run(workdir, "finite", "aims", 0.001)
    semi = _write_run(workdir, "semi", "transiesta", 0.002)
    payload = compare(finite, semi)
    assert payload["comparison_class"] == "qualitative_only"
    assert math.isclose(payload["quantities"]["G_over_G0"]["ratio_semi_over_finite"],
                        2.0)
    assert math.isclose(payload["quantities"]["G_over_G0"]["delta_dex"],
                        math.log10(2.0))
    assert any("背板不同" in caveat for caveat in payload["caveats"])
    assert any("离散共振" in caveat for caveat in payload["caveats"])


def test_same_method_matching_protocol_is_comparable(workdir):
    left = _write_run(workdir, "left", "aims", 0.001, protocol_sha="same")
    right = _write_run(workdir, "right", "aims", 0.002, protocol_sha="same")
    payload = compare(left, right)
    assert payload["comparison_class"] == "same_method"


def test_geometry_mismatch_downgrades(workdir):
    left = _write_run(workdir, "left", "aims", 0.001, molecule_sha="a" * 64)
    right = _write_run(workdir, "right", "aims", 0.002, molecule_sha="b" * 64)
    payload = compare(left, right)
    assert payload["comparison_class"] == "qualitative_only"
    assert any("输入几何" in caveat for caveat in payload["caveats"])


def test_render_contains_tables_and_scope_statement(workdir):
    finite = _write_run(workdir, "finite", "aims", 0.001)
    semi = _write_run(workdir, "semi", "transiesta", 0.002)
    markdown = render_markdown(compare(finite, semi))
    assert "### 协议对照" in markdown
    assert "### 数值" in markdown
    assert "仅定性" in markdown
    assert "不是实验验证" in markdown


def test_cli_writes_markdown_and_json_and_strict(workdir, capsys):
    finite = _write_run(workdir, "finite", "aims", 0.001)
    semi = _write_run(workdir, "semi", "transiesta", 0.002)
    out = workdir / "compare.md"
    json_out = workdir / "compare.json"
    code = main(["electrode-compare", str(finite), str(semi),
                 "--out", str(out), "--json-out", str(json_out), "--strict"])
    assert code == 1
    assert "仅定性" in out.read_text(encoding="utf-8")
    payload = json.loads(json_out.read_text(encoding="utf-8"))
    assert payload["schema"] == "smj.electrode-compare.v1"
    assert payload["comparison_class"] == "qualitative_only"
    assert payload["quantities"]["G_over_G0"]["ratio_semi_over_finite"] == 2.0
    assert main(["electrode-compare", str(finite), str(semi)]) == 0
    stdout = capsys.readouterr().out
    assert "### 数值" in stdout
