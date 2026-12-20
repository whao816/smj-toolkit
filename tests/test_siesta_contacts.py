"""`smj contacts` 的计划合法性与只读对照。"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from smj.scan import ScanError
from smj.siesta.contacts import (
    SCHEMA,
    build_contact_plan,
    collect_run,
    compare_runs,
    parse_heights,
    parse_motifs,
    parse_sites,
    render_compare,
    render_plan,
    write_contact_plan,
)


def _baseline(workdir: Path, *, in_plane=(3, 3), backend="transiesta", extra="") -> Path:
    target = workdir / "smj.yaml"
    target.write_text(
        "run:\n  name: base\n  mode: local\n"
        "molecule:\n  xyz: mol.xyz\n"
        "electrode:\n  nlayers: 3\n  au_per_electrode: 20\n"
        "transport:\n  backend: %s\n"
        "siesta:\n  electrode:\n    in_plane: [%d, %d]\n%s"
        % (backend, in_plane[0], in_plane[1], extra),
        encoding="utf-8")
    return target


def test_axis_parsers_reject_unknown_values():
    assert parse_motifs("flat,adatom,flat") == ["flat", "adatom"]
    assert parse_heights("2.35, 2.5,2.35") == [2.35, 2.5]
    assert parse_sites("top,bridge") == ["top", "bridge"]
    with pytest.raises(ScanError, match="未知 motif"):
        parse_motifs("molecule")
    with pytest.raises(ScanError, match="--height 必须"):
        parse_heights("0")
    with pytest.raises(ScanError, match="未知 flat 位点"):
        parse_sites("hollow")


def test_site_is_rejected_for_non_flat_motifs(workdir):
    base = _baseline(workdir)
    with pytest.raises(ScanError, match="--site 只对 flat"):
        build_contact_plan(base, motifs=["flat", "adatom"], heights=[2.35],
                           sites=["top"], out_dir=workdir / "scan")


def test_plan_expands_axes_and_mirrors_both_sides(workdir):
    base = _baseline(workdir)
    plan = build_contact_plan(base, motifs=["flat", "adatom"], heights=[2.3, 2.4],
                              out_dir=workdir / "scan")
    assert [axis["key"] for axis in plan["axes"]] == [
        "siesta.contact.left.motif", "siesta.contact.left.height"]
    assert len(plan["variants"]) == 4
    assert plan["study"]["side"] == "both"
    manifest = write_contact_plan(plan)
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["study"]["kind"] == "contacts"
    first = data["variants"][0]
    assert first["values"]["siesta.contact.left.motif"] == "flat"
    import yaml

    config = yaml.safe_load(Path(first["config"]).read_text(encoding="utf-8"))
    assert config["siesta"]["contact"]["right"] == config["siesta"]["contact"]["left"]
    assert "尚未提交" in render_plan(plan, manifest)


def test_plan_flat_site_axis_and_one_side_only(workdir):
    base = _baseline(workdir)
    plan = build_contact_plan(base, motifs=["flat"], heights=[2.35],
                              sites=["top", "bridge"], side="right",
                              out_dir=workdir / "scan")
    assert [axis["key"] for axis in plan["axes"]] == [
        "siesta.contact.right.motif", "siesta.contact.right.height",
        "siesta.contact.right.site"]
    assert len(plan["variants"]) == 2
    assert "siesta" not in plan["variants"][0]["config"] or "left" not in (
        plan["variants"][0]["config"]["siesta"].get("contact") or {})


def test_plan_normalizes_site_for_non_flat_motifs(workdir):
    """基线遗留 site: top 不能带进 adatom——真实 run 就是这样在 junction_relax 才炸。"""
    import yaml

    base = _baseline(workdir, extra="  contact:\n    left:\n      site: top\n")
    plan = build_contact_plan(base, motifs=["flat", "adatom"], heights=[2.35],
                              out_dir=workdir / "scan")
    manifest = write_contact_plan(plan)
    sites = {}
    for variant in json.loads(manifest.read_text(encoding="utf-8"))["variants"]:
        config = yaml.safe_load(Path(variant["config"]).read_text(encoding="utf-8"))
        contact = config["siesta"]["contact"]
        sites[variant["values"]["siesta.contact.left.motif"]] = (
            contact["left"]["site"], contact["right"]["site"])
    assert sites == {"flat": ("top", "top"), "adatom": ("apex", "apex")}


def test_plan_enforces_variant_cap(workdir):
    base = _baseline(workdir)
    with pytest.raises(ScanError, match="超过上限 2"):
        build_contact_plan(base, motifs=["flat", "adatom"], heights=[2.3, 2.4],
                           out_dir=workdir / "scan", max_variants=2)


def test_plan_rejects_trimer_footprint_too_small(workdir):
    base = _baseline(workdir, in_plane=(1, 3))
    with pytest.raises(ScanError, match="min\\(nx, ny\\) >= 2"):
        build_contact_plan(base, motifs=["trimer"], heights=[2.35],
                           out_dir=workdir / "scan")


def test_plan_requires_transiesta_backend(workdir):
    base = _baseline(workdir, backend="aitranss")
    with pytest.raises(ScanError, match="transport.backend: transiesta"):
        build_contact_plan(base, motifs=["flat"], heights=[2.35], out_dir=workdir / "scan")


# --------------------------------------------------------------------------- #
# 对照
# --------------------------------------------------------------------------- #
def _run(root: Path, name: str, *, motif="flat", site="top", final="top",
         migrated=False, g=1.8e-3, kgrid=(3, 3, 1), with_contacts_json=True) -> Path:
    directory = root / name
    for sub in ("siesta_junction_relax", "junction_analyze", "tbtrans_te"):
        (directory / sub).mkdir(parents=True)
    (directory / "run_spec.json").write_text(json.dumps({
        "molecule": {"sha256": "same"}, "config": {"siesta": {"basis": {"Au": "DZP"}}}
    }), encoding="utf-8")
    geometry = {"contacts": {side: {"motif": motif, "site": site, "height_A": 2.35,
                                   "anchor_id": 1} for side in ("left", "right")}}
    (directory / "siesta_junction_relax" / "geometry.json").write_text(
        json.dumps(geometry), encoding="utf-8")
    report = {"passed": True, "issues": [],
              "contacts": {side: {"final_site": final, "initial_site": site,
                                  "motif": motif, "migrated": migrated,
                                  "coordination": 1} for side in ("left", "right")}}
    if with_contacts_json:
        (directory / "siesta_junction_relax" / "contacts.json").write_text(
            json.dumps(report), encoding="utf-8")
    results = {"G_over_G0": g, "G_S": 7.748091729863649e-05 * g, "fermi_eV": 0.1981,
               "smearing_eV": 0.01, "spin": "unpolarized", "temperature_K": 300.0,
               "physical_verdict": "inconclusive", "warnings": [],
               "upstream_sha256": {"siesta_electrode/electrode.json": "aa"},
               "contacts": report["contacts"]}
    (directory / "junction_analyze" / "results.json").write_text(
        json.dumps(results), encoding="utf-8")
    (directory / "tbtrans_te" / "spectrum.json").write_text(
        json.dumps({"kgrid": list(kgrid)}), encoding="utf-8")
    return directory


def test_compare_flags_migration_and_protocol_difference(workdir):
    records = [
        collect_run(_run(workdir, "flat-top")),
        collect_run(_run(workdir, "flat-bridge", site="bridge", final="bridge", g=2.1e-3)),
        collect_run(_run(workdir, "adatom-hollow", motif="adatom", site="apex",
                         final="hollow", migrated=True, g=5e-3)),
        collect_run(_run(workdir, "adatom-k5", motif="adatom", site="apex",
                         g=6e-3, kgrid=(5, 5, 1))),
    ]
    result = compare_runs(records)
    assert result["schema"] == SCHEMA
    assert result["protocol"]["consistent"] is False
    by_name = {row["run"]: row for row in result["rows"]}
    assert by_name["adatom-hollow"]["migrated"] is True
    assert by_name["adatom-hollow"]["eligible"] is False
    assert by_name["adatom-k5"]["protocol_differs"] is True
    assert by_name["adatom-k5"]["eligible"] is False
    assert set(result["groups"]) == {"flat"}
    assert result["groups"]["flat"]["count"] == 2
    text = render_compare(result)
    assert "位点迁移" in text
    assert "protocol-differs" in text
    assert "不判最优接触" in text


def test_compare_does_not_flag_missing_results_as_protocol_mismatch(workdir):
    """未跑完的变体没有协议信息，应显示缺失，而不是"协议不一致"。"""
    ok = collect_run(_run(workdir, "flat-top"))
    empty = workdir / "adatom-unfinished"
    (empty / "siesta_junction_relax").mkdir(parents=True)
    (empty / "siesta_junction_relax" / "geometry.json").write_text(
        json.dumps({"contacts": {"left": {"motif": "adatom", "site": "apex",
                                          "height_A": 2.35, "anchor_id": 1}}}),
        encoding="utf-8")
    partial = collect_run(empty)
    assert partial["status"] == "partial"

    result = compare_runs([ok, partial])
    by_name = {row["run"]: row for row in result["rows"]}
    assert by_name["adatom-unfinished"]["protocol_differs"] is False
    assert by_name["adatom-unfinished"]["eligible"] is False
    text = render_compare(result)
    assert "protocol-differs" not in text


def test_compare_rejects_empty_input():
    with pytest.raises(ScanError):
        compare_runs([])


def test_collect_run_falls_back_to_results_json(workdir):
    run = _run(workdir, "legacy", with_contacts_json=False)
    record = collect_run(run)
    assert record["status"] == "ok"
    assert record["achieved"]["left"]["final_site"] == "top"
    assert record["achieved"]["left"]["migrated"] is False


def test_collect_run_marks_missing_products(workdir):
    run = workdir / "empty"
    (run / "junction_analyze").mkdir(parents=True)
    record = collect_run(run)
    assert record["status"] == "missing"
    assert "siesta_junction_relax/geometry.json" in record["missing"]
    assert "junction_analyze/results.json" in record["missing"]


def test_compare_separates_temperature_not_output_hash(workdir):
    first = collect_run(_run(workdir, "one"))
    other = _run(workdir, "two")
    path = other / "junction_analyze/results.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    data["upstream_sha256"]["transiesta_scf/scf.json"] = "new"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert compare_runs([first, collect_run(other)])["groups"]["flat"]["count"] == 2
    data["temperature_K"] = 600
    path.write_text(json.dumps(data), encoding="utf-8")
    second = collect_run(other)
    for pair in ([first, second], [second, first]):
        assert not any(r["eligible"] for r in compare_runs(pair)["rows"])
