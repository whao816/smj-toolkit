"""C2 feature tracking over an explicitly ordered, already analysed series."""
from __future__ import annotations

import json
import math
from collections import defaultdict
from pathlib import Path

from . import __version__
from .provenance import canonical_json
from .siesta.io import sha

SCHEMA = "smj.tracking.v1"


def _read(path, schema):
    path = Path(path).resolve()
    data = json.loads(path.read_text(encoding="utf-8"))
    canonical_json(data)
    if not isinstance(data, dict) or data.get("schema") != schema:
        raise ValueError(f"{path}: 需要 {schema}")
    return data, path


def _number(value):
    return type(value) in (int, float) and math.isfinite(value)


def _ordered_members(series):
    # B3 keeps measurements in structure; rows.value is a planned label, not x.
    measured = "structure" in series
    rows = [r for r in series.get("structure", series.get("rows", []))
            if r.get("destination", "eligible") == "eligible" and _number(r.get("frame"))]
    if not rows:
        raise ValueError("series.json 没有可用于追踪的 eligible frame")
    if measured:
        rows = [r for r in rows if r["status"] == "ok" and _number(r.get("coordinate"))]
        if not rows:
            raise ValueError("B3 没有可用的实测结构坐标")
    if any(not _number(r.get("coordinate")) for r in rows):
        if series.get("schema") == "smj.series.v1" and series.get("parameters", {}).get("axis"):
            raise ValueError("追踪需要 B3 的 structure 实测坐标，不能用 frame 代替")
        order_key = lambda r: (r["frame"], r["source_id"])
    else:
        order_key = lambda r: (r["coordinate"], r["frame"], r["source_id"])
    ordered = sorted(rows, key=order_key)
    coordinates = [r.get("coordinate") for r in ordered]
    if all(_number(x) for x in coordinates) and len(set(coordinates)) != len(coordinates):
        raise ValueError("追踪序列存在重复几何坐标，无法确定先后")
    frames = sorted({int(r["frame"]) for r in series.get("rows", []) if _number(r.get("frame"))})
    if not frames:
        frames = sorted({int(r["frame"]) for r in rows})
    present = {int(r["frame"]) for r in rows}
    missing = [x for x in range(frames[0], frames[-1] + 1) if x not in present]
    return ordered, missing


def _candidates(features, source_id, kind):
    out = []
    for row in features.get("extrema", []):
        if (row.get("source_id") == source_id and row.get("channel", "total") == "total"
                and row.get("kind") == kind and row.get("status", "ok") == "ok"
                and _number(row.get("energy_eV"))):
            out.append(row)
    # A sample present in overlapping C1 windows is only one candidate.
    unique = {(x.get("start_index"), x.get("end_index"), x["energy_eV"]): x for x in out}
    return sorted(unique.values(), key=lambda x: x["energy_eV"])


def build_tracking(features_path, series_path, *, kind="dip", max_shift_ev=0.1):
    features, feature_file = _read(features_path, "smj.features.v1")
    series, series_file = _read(series_path, "smj.series.v1")
    if kind not in ("peak", "dip"):
        raise ValueError("--kind 只能是 peak 或 dip")
    if not _number(max_shift_ev) or max_shift_ev <= 0:
        raise ValueError("--max-shift-ev 必须是有限正数")
    fp = features.get("parameters", {})
    sp = series.get("parameters", {})
    if not fp.get("response_sha256") or sp.get("response_sha256") != fp["response_sha256"]:
        raise ValueError("hash_mismatch: features.json 与 series.json 不是同一 response")
    if "series_sha256" in fp and fp["series_sha256"] != sha(series_file):
        raise ValueError("hash_mismatch: C1 绑定了另一份 series.json")
    members, missing_frames = _ordered_members(series)
    by_source = {r["source_id"]: r for r in members}
    if len(by_source) != len(members):
        raise ValueError("series.json 每个 frame 必须对应唯一 source_id")
    tracks = []
    first = members[0]
    candidates_by_id = {sid: _candidates(features, sid, kind) for sid in by_source}
    for candidate in candidates_by_id[first["source_id"]]:
        track = {
            "track_id": f"{kind}-{len(tracks)+1:03d}",
            "kind": kind, "status": "complete", "break_reasons": [],
            "source_ids": [], "points": [],
        }
        previous = None
        for index, member in enumerate(members):
            candidates = candidates_by_id[member["source_id"]]
            point_base = {
                "source_id": member["source_id"], "member_id": member.get("member_id"),
                "frame": member["frame"], "coordinate": member.get("coordinate"),
            }
            if index == 0:
                chosen = candidate
            else:
                previous_member = members[index-1]
                if abs(member["frame"] - previous_member["frame"]) > 1 and missing_frames:
                    track["status"] = "interrupted"
                    track["break_reasons"].append("frame_gap")
                    break
                if any(member.get(k) != previous_member.get(k) for k in ("group_id", "segment_id")):
                    track["status"] = "interrupted"
                    track["break_reasons"].append("segment_change")
                    break
                if not candidates:
                    track["status"] = "interrupted"
                    track["break_reasons"].append("missing_feature")
                    break
                distances = sorted(((abs(c["energy_eV"] - previous["energy_eV"]), c)
                                    for c in candidates), key=lambda item: item[0])
                chosen_distance, chosen = distances[0]
                local = max(float(chosen.get("local_step_eV") or 0.), 1e-12)
                if len(distances) > 1 and distances[1][0] - chosen_distance <= local:
                    track["status"] = "interrupted"
                    track["break_reasons"].append("ambiguous_candidates")
                    break
                if chosen_distance > max_shift_ev:
                    track["status"] = "interrupted"
                    track["break_reasons"].append("max_shift_exceeded")
                    break
            point = dict(point_base, energy_eV=chosen["energy_eV"],
                         local_step_eV=chosen.get("local_step_eV"),
                         match_error_eV=None if previous is None
                         else abs(chosen["energy_eV"] - previous["energy_eV"]))
            track["points"].append(point)
            track["source_ids"].append(member["source_id"])
            previous = chosen
        if missing_frames:
            track["status"] = "interrupted"
            track["break_reasons"].append("frame_gap")
        if track["status"] == "interrupted":
            track["break_reasons"] = sorted(set(track["break_reasons"]))
        tracks.append(track)
    # A nearest neighbour may be unique for each predecessor, but shared by
    # two predecessors. Stop both before the merge; never resolve by row order.
    for index in range(1, len(members)):
        owners = defaultdict(list)
        for track in tracks:
            if len(track["points"]) > index:
                owners[track["points"][index]["energy_eV"]].append(track)
        for peers in owners.values():
            if len(peers) > 1:
                for track in peers:
                    del track["points"][index:]
                    del track["source_ids"][index:]
                    track["status"] = "interrupted"
                    track["break_reasons"] = ["ambiguous_candidates"]
    return {
        "schema": SCHEMA, "tool_version": __version__,
        "parameters": {
            "features": str(feature_file), "series": str(series_file),
            "features_sha256": sha(feature_file), "series_sha256": sha(series_file),
            "kind": kind, "max_shift_eV": float(max_shift_ev),
            "ordering": "coordinate, then frame, then source_id",
            "matching": "nearest same-kind candidate; local-step ambiguity interrupts",
            "frame_gap_policy": "never bridge missing integer frames",
        },
        "tracks": tracks,
        "issues": ([{"code": "frame_gap", "reason": f"缺少 frame: {missing_frames}",
                     "fields": ["rows"]}] if missing_frames else []),
        "summary": {
            "member_count": len(members), "track_count": len(tracks),
            "complete_tracks": sum(t["status"] == "complete" for t in tracks),
            "interrupted_tracks": sum(t["status"] == "interrupted" for t in tracks),
        },
    }


def successful(data, strict=False):
    if not data["tracks"]:
        return False
    return not strict or all(track["status"] == "complete" for track in data["tracks"])
