"""Finite Au cluster: one deterministic surface pose per explicit input row."""
from __future__ import annotations

import math
from pathlib import Path
from tempfile import TemporaryDirectory

import yaml

from .contact_geometry import SIDES, atom_id, chemistry, cluster_sides, read_atoms
from .junction.contacts import SITE_KINDS, enumerate_sites, place_anchor, score_contact
from .junction.geometry import Atom, sub, unit
from .junction.surface_index import surface_layer
from .provenance import canonical_json, sha256_text
from .siesta.io import dump, read_json, sha

INPUTS = ("electrode_geometry", "electrode_metadata", "molecule")
POSE_FIELDS = {"site", "distance_A", "tilt_deg", "azimuth_deg"}


class _PoseLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        data = super().construct_mapping(node, deep)
        if len(data) != len(node.value):
            raise ValueError(f"--poses 第 {node.start_mark.line + 1} 行附近有重复字段")
        return data


def _read_manifest(path, limit):
    try:
        data = yaml.load(path.read_text(encoding="utf-8"), Loader=_PoseLoader)
    except yaml.YAMLError as exc:
        raise ValueError(f"--poses: {exc}") from exc
    fields = {"schema", *INPUTS, "side", "anchor_index", "poses"}
    if (not isinstance(data, dict) or set(data) != fields or data["schema"] != "smj.poses-input.v1"
            or any(not isinstance(data[k], str) or not data[k].strip() for k in INPUTS)):
        raise ValueError("--poses 需要 smj.poses-input.v1，字段为 " + ", ".join(sorted(fields)))
    rows = data["poses"]
    if data["side"] not in SIDES:
        raise ValueError("--poses: side 只能为 left 或 right，不能自动补另一侧")
    if not isinstance(rows, list) or not rows:
        raise ValueError("--poses: poses 必须是非空显式列表")
    if len(rows) > limit:
        raise ValueError(f"--poses: {len(rows)} 行超过上限 {limit}（--max-variants）")
    for i, row in enumerate(rows, 1):
        if (not isinstance(row, dict) or set(row) != POSE_FIELDS or not isinstance(row["site"], str)
                or any(type(row[k]) not in (int, float) or not math.isfinite(row[k])
                       for k in POSE_FIELDS - {"site"})
                or not row["distance_A"] > 0 or not 0 <= row["tilt_deg"] <= 90
                or not 0 <= row["azimuth_deg"] < 360):
            raise ValueError(f"poses[{i}] 需 site、distance_A>0、0≤tilt_deg≤90、0≤azimuth_deg<360")
    return data


def _candidate(i, row, sites, electrode, molecule, direction):
    # A kind alone selects one best legal location. A full label locks its metal IDs.
    requested = row["site"]
    distance, tilt, azimuth = (float(row[k]) for k in ("distance_A", "tilt_deg", "azimuth_deg"))
    legal = []
    for site in sites:
        if requested not in (site.kind, site.label):
            continue
        pose = place_anchor(molecule, 0, site, direction, distance, tilt, azimuth)
        score = score_contact(electrode, pose)
        if score["clashes"] or not score["bond_ok"]:
            continue
        key = (score["dev_A"], -score["min_separation_A"], SITE_KINDS.index(site.kind), site.members)
        legal.append((key, pose, score))
    if not legal:
        raise ValueError(f"poses[{i}] {requested!r} 在指定侧没有合法候选：核对位点、Au–S 距离和碰撞")
    key, pose, score = min(legal, key=lambda item: item[0])
    # Keep the exact requested parameters, not the rounded display fields.
    placement = dict(pose.as_dict(), distance_A=distance, tilt_deg=tilt, azimuth_deg=azimuth)
    return key, dict(input_row=i, pose=placement, score=score)


def build_pose_plan(config, manifest, *, max_variants=32):
    """Read the named inputs only. Never call a stage or expand a parameter grid."""
    if config.transport.backend != "aitranss" or config.electrode.element != "Au":
        raise ValueError("--poses 仅支持 AIMS/aitranss 有限 Au 团簇")
    path = Path(manifest).resolve()
    inputs = {"config": config.source, "manifest": path}
    manifest_hash = sha(path)
    data = _read_manifest(path, max_variants)
    inputs.update({k: (path.parent / data[k]).resolve() for k in INPUTS})
    digests = {k: sha(v) for k, v in inputs.items()}
    if digests["manifest"] != manifest_hash:
        raise ValueError("--poses 在读取期间发生变化")
    configured = config.molecule_xyz()
    if configured and configured.resolve() != inputs["molecule"]:
        raise ValueError("清单的 molecule 必须与配置 molecule.xyz 指向同一文件")
    atoms = read_atoms(inputs["electrode_geometry"])
    meta = read_json(inputs["electrode_metadata"])
    if meta.get("surface_fingerprint") not in (None, digests["electrode_geometry"]):
        raise ValueError("electrode_metadata.json 的 surface_fingerprint 与电极几何不一致")
    molecule = read_atoms(inputs["molecule"])
    side = data["side"]
    anchor = atom_id(data["anchor_index"], len(molecule), "anchor_index")
    specified = getattr(config.electrode, f"{side}_anchor")
    if specified not in ("S", str(anchor)) or chemistry(molecule, anchor) != "thiolate":
        raise ValueError("指定锚点须与配置一致；仅支持已去氢的 Au–S 硫醇盐初猜，不适用于硫醚、完整硫醇或其他锚定")
    sulfurs = [i for i, atom in enumerate(molecule, 1) if atom.element == "S"]
    if specified == "S" and len(sulfurs) == 2 and anchor != sulfurs[SIDES.index(side)]:
        raise ValueError("anchor_index 与配置中按 S 出现顺序指定的左右侧不符")
    part = cluster_sides(atoms, meta, "Au")[side]
    tip = part["tip_id"]
    direction = unit(sub(atoms[part["anchor_id"] - 1].coord(), atoms[tip - 1].coord()))
    members = [i - 1 for i in part["members"] if i != tip]
    layer = surface_layer(atoms, members, direction)["layer"]
    # The existing hollow construction needs the bridge edge graph.
    kinds = {r["site"].partition(":")[0] for r in data["poses"]}
    if "hollow" in kinds:
        kinds.add("bridge")
    sites = enumerate_sites(atoms, layer, tuple(sorted(kinds)))
    electrode = [atoms[i] for i in members]
    # The kernel scores non-anchor rows after index 0. Put the selected atom
    # first, at the origin, without changing the external one-based numbering.
    selected = molecule.pop(anchor - 1)
    local = [Atom("S", 0., 0., 0.)] + [Atom(a.element, *sub(a.coord(), selected.coord())) for a in molecule]
    identity = [side, anchor, *(digests[k] for k in INPUTS)]
    ranked = []
    seen = set()
    for i, row in enumerate(data["poses"], 1):
        key, candidate = _candidate(i, row, sites, electrode, local, direction)
        cid = sha256_text(canonical_json([*identity, candidate["pose"]]))
        if cid in seen:
            raise ValueError(f"poses[{i}] 与前一候选重复")
        seen.add(cid)
        ranked.append((key, cid, dict(candidate, candidate_id=cid)))
    files = [dict(role=k, path=str(p), sha256=digests[k]) for k, p in inputs.items()]
    if any(sha(f["path"]) != f["sha256"] for f in files):
        raise ValueError("姿态输入在读取期间发生变化")
    return dict(schema="smj.poses.v1", backend="aitranss", scope="single_side_initial_guess",
                side=side, anchor_index=anchor, index_base=1, anchor_chemistry="thiolate",
                excluded_tip_id=tip, files=files, candidates=[item for _, _, item in sorted(ranked)])


def write_pose_plan(plan, out, *, run_dir):
    target = Path(out).resolve()
    if target.is_relative_to(Path(run_dir).resolve()):
        raise ValueError("--out 不能位于配置指定的运行目录内")
    for f in plan["files"]:
        parent = Path(f["path"]).parent
        if (parent / "state.json").is_file() and target.is_relative_to(parent):
            raise ValueError("--out 不能位于输入运行目录内")
        if (parent.parent / "state.json").is_file() and target.is_relative_to(parent.parent):
            raise ValueError("--out 不能位于输入运行目录内")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ValueError("--out 必须是新目录或空目录")
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".smj-poses-", dir=target.parent) as temp:
        bundle = Path(temp) / "bundle"
        bundle.mkdir()
        if read_json(dump(bundle / "poses.json", plan)) != plan:
            raise ValueError("姿态清单回读不一致")
        if target.exists():
            target.rmdir()
        bundle.rename(target)
    return target / "poses.json"
