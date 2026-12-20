"""C2 / F06: geometry-ordered nearest-neighbour tracking with explicit breaks."""
from __future__ import annotations

import json

import pytest


def _docs(workdir, energies, coordinates, *, bad=None, order=None):
    source_ids = [f"s{i}" for i in range(len(energies))]
    curves = [{"source_id": sid, "channel": "total", "energy_eV": [-1, 0, 1],
               "transmission": [0.1, 0.8, 0.1]} for sid in source_ids]
    extrema = []
    rows = []
    series_rows = []
    for i, (sid, energy, coordinate) in enumerate(zip(source_ids, energies, coordinates)):
        if bad == "double" and i == 1:
            values = [energy, energy + .002]
        else:
            values = [energy]
        for value in values:
            extrema.append({"source_id": sid, "channel": "total", "window_id": 0,
                            "kind": "dip", "candidate_kind": "dip", "energy_eV": value,
                            "transmission": .01, "local_step_eV": .01, "status": "ok",
                            "reason_codes": []})
        rows.append({"source_id": sid, "channel": "total", "status": "ok"})
        series_rows.append({"source_id": sid, "member_id": f"m{i}", "frame": i,
                            "coordinate": coordinate, "group_id": "g", "destination": "eligible",
                            "geometry_sha256": f"g{i}"})
    if bad == "missing":
        series_rows.pop(1)
    if bad == "far":
        extrema[-1]["energy_eV"] = energies[-1] + .5
    if order:
        series_rows = [series_rows[i] for i in order]
    response = {"schema": "smj.response.v1", "parameters": {"response_sha256": "r"*64},
                "sources": [], "rows": [], "checks": [], "issues": []}
    features = {"schema": "smj.features.v1", "parameters": {"response_sha256": "r"*64},
                "sources": [], "rows": rows, "intervals": [], "extrema": extrema,
                "pairs": [], "windows": [], "issues": [], "summary": {}}
    series = {"schema": "smj.series.v1", "parameters": {"response": "response.json",
               "response_sha256": "r"*64}, "sources": [], "rows": series_rows,
              "checks": [], "issues": [], "groups": [], "summary": {}}
    fpath = workdir / "features.json"; spath = workdir / "series.json"
    fpath.write_text(json.dumps(features), encoding="utf-8")
    spath.write_text(json.dumps(series), encoding="utf-8")
    return fpath, spath


def test_f06_geometry_order_and_local_grid_error(workdir):
    from smj.feature_tracking import build_tracking

    features, series = _docs(workdir, [-.2, -.18, -.16], [2, 0, 1], order=[2, 0, 1])
    result = build_tracking(features, series, kind="dip", max_shift_ev=.1)
    track, = result["tracks"]
    assert track["status"] == "complete"
    assert [p["coordinate"] for p in track["points"]] == [0, 1, 2]
    assert [p["energy_eV"] for p in track["points"]] == pytest.approx([-.18, -.16, -.2])
    assert max(p["match_error_eV"] for p in track["points"][1:]) <= .05


@pytest.mark.parametrize("bad,code", [("missing", "frame_gap"), ("double", "ambiguous_candidates"),
                                      ("far", "max_shift_exceeded")])
def test_f06_breaks_are_not_bridged(workdir, bad, code):
    from smj.feature_tracking import build_tracking

    features, series = _docs(workdir, [-.2, -.15, -.1], [0, 1, 2], bad=bad)
    result = build_tracking(features, series, kind="dip", max_shift_ev=.1)
    assert any(track["status"] == "interrupted" and code in track["break_reasons"]
               for track in result["tracks"])
