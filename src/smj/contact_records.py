"""B1: two-sided local contact evidence, independent of transport availability."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from . import __version__
from .checks import DEFAULT_CONTACT_DISTANCE, METAL_ELEMENTS
from .contact_geometry import SIDES, atom_id, chemistry, cluster_sides, read_atoms
from .errors import SmjError
from .junction.electrode import FCC_LATTICE_A
from .junction.geometry import Atom
from .provenance import canonical_json
from .response_input import Archive, InputError, checked_config
from .siesta.contacts import collect_run
from .siesta.geometry import _neighbors
from .siesta.io import read_json, sha
from .state import RunState, electronic_stages


def _optional(archive, relative, *receipts):
    if not (archive.root / relative).is_file():
        return {}
    archive.record_file(relative, *receipts)
    return read_json(archive.root / relative)


def _number(value, field):
    if value is not None and (type(value) not in (float, int) or not math.isfinite(value)):
        raise ValueError(f"{field} 不是有限数值")
    return value


def _agree(label, actual, expected):
    if expected is not None and actual != expected:
        raise ValueError(f"{label} 不一致：{actual!r} / {expected!r}")


def _require_collected(state, name):
    stage = state.stage(name)
    if stage.status != "collected":
        raise InputError("not_collected", f"{name} 尚未采集，不能采用残留文件")
    return stage


def _aims(archive, state, config):
    """Measure on the geometry passed to SCF, never on the initial tip guess."""
    build = _require_collected(state, "electrode_build")
    scf = _require_collected(state, "aims_scf")
    tip = state.stage("aims_tip_relax")
    meta_path = "electrode_build/electrode_metadata.json"
    geom = "aims_scf/geometry.in"
    archive.info.update(
        geometry_sha256=archive.record_file(geom, scf.inputs_sha256, scf.outputs_sha256),
        metadata_sha256=archive.record_file(meta_path, build.outputs_sha256),
        geometry_job_id=tip.job_id, scf_job_id=scf.job_id)
    meta = read_json(archive.root / meta_path)
    atoms = read_atoms(archive.root / geom)
    summary = (_optional(archive, "aims_tip_relax/input_summary.json", tip.inputs_sha256)
               if tip.status == "collected" else {})
    cfg = config.get("electrode", {})
    metal = summary.get("tip_element") or cfg.get("element") or atoms[
        atom_id(meta.get("left_tip_index"), len(atoms), "left_tip_index") - 1].element
    if metal not in METAL_ELEMENTS and metal not in FCC_LATTICE_A:
        raise ValueError(f"无法核实电极金属：{metal}")
    _agree("电极元素", metal, cfg.get("element"))
    ownership = cluster_sides(atoms, meta, metal)
    strip = summary.get("strip_thiol_h") or {}
    pinned = summary.get("contact_pinned", cfg.get("pin_contact"))
    _agree("接触约束", pinned, cfg.get("pin_contact"))
    placement = summary.get("placement_distance_A", cfg.get("anchor_au_s_target") or cfg.get("au_tip_distance"))
    sides = {}
    for side, part in ownership.items():
        anchor = part["anchor_id"]
        _agree(f"{side} linker", anchor, summary.get(f"{side}_anchor"))
        original = strip.get(f"{side}_anchor_in", summary.get(f"{side}_anchor"))
        if original is not None and (type(original) is not int or original < 1):
            raise ValueError(f"{side} 原分子锚点编号无效")
        atom = atoms[anchor - 1]
        selector = cfg.get(f"{side}_anchor")
        if selector is not None:
            if str(selector).isdigit():
                _agree(f"{side} 原子编号", int(selector), original)
                original = int(selector)
            else:
                _agree(f"{side} 锚元素", atom.element, selector)
        distances = sorted((math.dist(atom.coord(), atoms[i - 1].coord()), i) for i in part["members"])
        nearest, partner = distances[0]
        sides[side] = dict(
            anchor_id=anchor, original_anchor_id=original, anchor_element=atom.element,
            anchor_chemistry=chemistry(atoms, anchor), metal_element=metal, assignment=part["assignment"],
            intended=dict(site=None, tip_id=part["tip_id"], distance_A=_number(placement, "placement_distance_A"),
                          tip_direction=cfg.get("tip_direction")),
            achieved=dict(site=None, migrated=None, nearest_distance_A=nearest, nearest_metal_id=partner,
                          coordination=sum(d <= DEFAULT_CONTACT_DISTANCE for d, _ in distances),
                          coordination_cutoff_A=DEFAULT_CONTACT_DISTANCE),
            constraints=dict(pin_contact=pinned, anchor_fixed=summary.get("contact_pinned")))
    separation = math.dist(*(atoms[sides[s]["anchor_id"] - 1].coord() for s in SIDES))
    return dict(sides=sides, geometry_kind="cluster_scf", independently_relaxed=None,
                gap_A=_number(meta.get("gap_A"), "gap_A"), anchor_separation_A=separation,
                removed_h_ids=strip.get("removed_h_indices"),
                torsion_deg=_number(meta.get("torsion_deg"), "torsion_deg"))


def _periodic_neighbors(device, meta, measured, cutoff, ids):
    """Audit image-aware neighbors against this side of the actual device."""
    saved = measured.get("neighbors")
    count = measured.get("coordination")
    if count is not None and (type(count) is not int or count < 0):
        raise ValueError("配位数不是非负整数")
    if saved is not None:
        _agree("邻接表与配位数", len(saved), count)
        if any(n["id"] not in ids for n in saved):
            raise ValueError("接触邻居不属于指定侧电极")
    xyz = np.asarray(device["positions"], dtype=float)
    cell = np.asarray(device["cell"], dtype=float)
    if (cell.shape != (3, 3) or not np.isfinite(cell).all()
            or np.linalg.svd(cell[:2, :2], compute_uv=False).min() < 1):
        raise ValueError("横向晶胞无效")
    point = xyz[meta["anchor_id"] - 1]
    if cutoff is not None:
        if not 0 < _number(cutoff, "coordination_cutoff_A") <= 10:
            raise ValueError("接触半径超出几何核验范围")
        observed = _neighbors(point, sorted(ids), xyz, cell, cutoff)
        _agree("最终几何与配位数", len(observed), count)
        if saved is not None:
            def keyed(items):
                return sorted((n["id"], n["image"], n["distance_A"]) for n in items)

            _agree("邻居数", len(saved), len(observed))
            for old, new in zip(keyed(saved), keyed(observed)):
                if old[:2] != new[:2] or not math.isclose(old[2], new[2], abs_tol=1e-6):
                    raise ValueError("接触邻居、周期像或距离与最终几何不符")
        if observed:
            return observed[0]
    # A detached anchor still has a nearest metal. Search only in the lateral
    # plane; the radius from one wrapped image bounds the exact nearest image.
    delta = xyz[np.asarray(sorted(ids)) - 1] - point
    rounded = np.rint(delta[:, :2] @ np.linalg.inv(cell[:2, :2]))
    bound = np.linalg.norm(delta - rounded @ cell[:2], axis=1).min()
    if not math.isfinite(bound) or bound > 100:
        raise ValueError("锚点到电极的距离超出器件几何核验范围")
    return _neighbors(point, sorted(ids), xyz, cell, float(bound) + 1e-8)[0]


def _siesta(archive, state, config):
    stage = _require_collected(state, "siesta_junction_relax")
    folder = "siesta_junction_relax/"
    geom = folder + "final_geometry.json"
    receipts = (stage.outputs_sha256, stage.inputs_sha256, stage.results.get("files", {}))
    reuse = _optional(archive, folder + "reuse.json", *receipts)
    if reuse:
        receipts += (reuse.get("files", {}),)
    archive.info.update(geometry_job_id=stage.job_id, geometry_sha256=archive.record_file(geom, *receipts))
    device = read_json(archive.root / geom)
    archive.info["intended_file"] = geom
    if not reuse and (archive.root / folder / "geometry.json").is_file():
        archive.info["intended_file"] = folder + "geometry.json"
        archive.record_file(folder + "geometry.json", *receipts)
    if (archive.root / folder / "contacts.json").is_file():
        archive.info["metadata_sha256"] = archive.record_file(folder + "contacts.json", *receipts)
    record = collect_run(archive.root, geometry_only=True)
    if record.get("relax_passed") is not None and type(record["relax_passed"]) is not bool:
        raise ValueError("contacts.json 的 passed 必须是布尔值或空值")
    cfg = config.get("siesta", {})
    if stage.results.get("fixed_geometry") or reuse.get("fixed_geometry") or cfg.get("fixed_geometry_from"):
        kind, independent = "fixed_geometry", False
    elif reuse or stage.results.get("reused_from") or cfg.get("reuse_relax_from"):
        kind, independent = "reused_relaxation", False
    elif stage.results.get("geometry_converged") is True:
        kind, independent = "relaxed", True
    else:
        kind, independent = "final_geometry", None
    elements, mapping = device["elements"], device["mapping"]
    xyz = np.asarray(device["positions"], dtype=float)
    n = len(elements)
    if xyz.shape != (n, 3) or not np.isfinite(xyz).all():
        raise ValueError("final_geometry.json 坐标或元素不完整")
    atoms = [Atom(el, *pt) for el, pt in zip(elements, xyz)]
    sides, occupied = {}, set()
    for side in SIDES:
        meta = device["contacts"][side]
        anchor = atom_id(meta["anchor_id"], n, f"{side} anchor_id")
        orig = meta["original_anchor_id"]
        if type(orig) is not int or orig < 1 or mapping["original_to_device"].get(str(orig)) != anchor:
            raise ValueError(f"{side} 原分子与器件锚点映射不一致")
        element = elements[anchor - 1]
        _agree(f"{side} 锚元素", element, meta["anchor_element"])
        selector = config.get("electrode", {}).get(f"{side}_anchor")
        if selector is not None:
            if str(selector).isdigit():
                _agree(f"{side} 原分子锚点", orig, int(selector))
            else:
                _agree(f"{side} 配置锚元素", element, selector)
        intended = record["intended"].get(side, {})
        measured = record["achieved"].get(side, {})
        for k in ("anchor_id", "site", "motif", "height_A"):
            _agree(f"{side} 预设 {k}", meta[k], intended.get(k))
        for k in ("anchor_id", "anchor_element", "motif"):
            _agree(f"{side} 实际 {k}", meta[k], measured.get(k))
        _agree(f"{side} 初始位点", meta["site"], measured.get("initial_site"))
        metals = [i for layer in meta["layer_ids"] for i in layer] + meta["tip_ids"]
        ids = {atom_id(i, n, f"{side} 金属") for i in metals}
        if (not ids or len(ids) != len(metals) or occupied.intersection(ids | {anchor})
                or anchor in ids or any(elements[i - 1] != "Au" for i in ids)
                or not set(device["electrode_ids"][side]) <= ids):
            raise ValueError(f"{side} 电极或锚点归属错误")
        occupied.update(ids | {anchor})
        cutoff = record.get("coordination_cutoff_A")
        nearest = _periodic_neighbors(device, meta, measured, cutoff, ids)
        site, migrated = measured.get("final_site"), measured.get("migrated")
        if migrated is not None and (type(migrated) is not bool or (site and site != meta["site"] and not migrated)):
            raise ValueError(f"{side} 位点和迁移标记不符")
        sides[side] = dict(
            anchor_id=anchor, original_anchor_id=orig, anchor_element=element,
            anchor_chemistry=chemistry(atoms, anchor), removed_h_ids=meta.get("removed_original_h_ids"), metal_element="Au",
            intended=dict(site=meta["site"], motif=meta["motif"], height_A=_number(meta["height_A"], "height_A")),
            achieved=dict(site=site, migrated=migrated, nearest_metal_id=nearest.get("id"),
                          nearest_distance_A=_number(nearest.get("distance_A"), "distance_A"),
                          image=nearest.get("image"), coordination=measured.get("coordination"),
                          coordination_cutoff_A=cutoff),
            constraints=dict(anchor_fixed=anchor in device["fixed_ids"] if "fixed_ids" in device else None,
                             description=device.get("constraints")))
    separation = math.dist(*(xyz[sides[s]["anchor_id"] - 1] for s in SIDES))
    return dict(sides=sides, geometry_kind=kind, independently_relaxed=independent,
                reused_from=reuse.get("source") or stage.results.get("reused_from"),
                gap_A=_number(device.get("gap_A"), "gap_A"), anchor_separation_A=separation,
                torsion_deg=_number(device.get("torsion_deg"), "torsion_deg"),
                removed_h_ids=mapping.get("removed_h_ids"), contact_audit_passed=record.get("relax_passed"),
                contact_issues=record["issues"])


def _one(root):
    archive = Archive(root)
    source = archive.info
    row = dict(sides={}, status="unavailable")
    issues = []
    try:
        archive.record_file("state.json")
        state = RunState.load(root / "state.json")
        order = electronic_stages(state.backend)
        transport = state.stage(order[-2])
        source.update(backend=state.backend, job_id=None if transport.job_id is None else str(transport.job_id),
                      transport_collected=transport.status == "collected",
                      chain_status="all_collected" if all(state.status(s) == "collected" for s in order) else "partial")
        spec = _optional(archive, "run_spec.json")
        config = checked_config(spec)
        _agree("输运后端", state.backend, config.get("transport", {}).get("backend"))
        if spec:
            source["run_spec_sha256"] = source["files"][-1]["sha256"]
        stages = (("siesta_junction_relax", "transiesta_scf") if state.backend == "transiesta"
                  else ("electrode_build", "aims_scf"))
        protocols = {state.stage(s).protocol_sha256 for s in (*stages, order[-2]) if state.status(s) == "collected"}
        protocols.add(spec.get("protocol_sha256"))
        protocols.discard(None)
        if len(protocols) > 1 or any(not isinstance(p, str) for p in protocols):
            raise InputError("identity_conflict", "几何、输运或配置的 protocol_sha256 不一致")
        source.update(protocol_sha256=next(iter(protocols), None), molecule_sha256=spec.get("molecule", {}).get("sha256"))
        read = _siesta if state.backend == "transiesta" else _aims
        values = read(archive, state, config)
        mol = config.get("molecule", {})
        values.update(charge=mol.get("charge"), multiplicity=mol.get("multiplicity"))
        canonical_json(values)
        for f in source["files"]:
            if sha(root / f["path"]) != f["sha256"]:
                raise InputError("hash_mismatch", f"{f['path']} 在读取期间发生变化")
        source["hash_status"] = "unverified" if source["missing_digests"] else "verified"
        if source["missing_digests"]:
            issues.append(dict(code="unverified_hash", reason="缺少采集摘要", fields=source["missing_digests"]))
        for side, c in values["sides"].items():
            if c.get("assignment") == "anchor_axis":
                issues.append(dict(code="inferred_partition", reason=f"{side} 仅按锚点轴分侧，缺原始电极索引",
                                   fields=[f"{side}_electrode_indices"]))
            required = ["coordination", "nearest_distance_A"]
            if state.backend == "transiesta":
                required += ["site", "migrated"]
            missing = [key for key in required if c["achieved"][key] is None]
            if missing:
                issues.append(dict(code="incomplete_contact", reason=f"{side} 接触证据不完整", fields=missing))
        row.update(values, status="partial" if issues else "ok")
    except (SmjError, OSError, ValueError, TypeError, IndexError, KeyError, AttributeError, ArithmeticError) as exc:
        code = exc.code if isinstance(exc, InputError) else (
            "missing_file" if isinstance(exc, FileNotFoundError) else "invalid_geometry")
        if code not in ("not_collected", "missing_file"):
            row["status"] = "invalid"
        if code == "hash_mismatch":
            source["hash_status"] = code
        issues.append(dict(code=code, reason=str(exc), fields=["geometry"]))
    source_id = archive.source_id
    source.update(source_id=source_id, status=row["status"])
    row.update(source_id=source_id, reason_codes=[i["code"] for i in issues])
    return source, row, [dict(i, source_id=source_id) for i in issues]


def build_contact_records(paths):
    """A stable, ungrouped inventory, including runs without a transport job."""
    roots = sorted({Path(p).resolve() for p in paths})
    if not roots or any(p.is_file() for p in roots):
        raise ValueError("--records-only 仅接受显式运行目录，不接受扫描清单")
    sources, rows, issues = [], [], []
    for root in roots:
        source, row, errors = _one(root)
        sources.append(source)
        rows.append(row)
        issues.extend(errors)
    statuses = {r["status"] for r in rows}
    return dict(schema="smj.contact-records.v1", tool_version=__version__, index_base=1,
                ok=bool(statuses & {"ok", "partial"}) and "invalid" not in statuses,
                sources=sources, rows=rows, issues=issues)


def _markdown(data):
    lines = ["# 双侧接触记录", "", "只读几何证据，编号从 1 开始。— 表示未知或不适用。"
             "接触审计仅为几何检查，通过不代表未迁移、输运收敛或不同构型可比。", "",
             "| 运行 / 后端 | 几何来源 | 侧 | 锚元素：原分子 → 器件 | 预设 → 实际 | 迁移 | 最近金属 / Å | 配位 | 接触审计 | 输运已采集 |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for source, row in zip(data["sources"], data["rows"]):
        name = Path(source["run_dir"]).name
        for side, c in row["sides"].items():
            achieved = c["achieved"]
            migrated = {True: "是", False: "否", None: "—"}[achieved["migrated"]]
            distance = achieved["nearest_distance_A"]
            cells = [f"{name} / {source['backend']}", row["geometry_kind"], side,
                     f"{c['anchor_element']}：{c['original_anchor_id'] or '—'} → {c['anchor_id']}",
                     f"{c['intended']['site'] or '—'} → {achieved['site'] or '—'}", migrated,
                     None if distance is None else f"{c['metal_element']}{achieved['nearest_metal_id']} / {distance:.5f}",
                     achieved["coordination"], {True: "通过", False: "未通过", None: "—"}[row.get("contact_audit_passed")],
                     "是" if source["transport_collected"] else "否"]
            lines.append("| " + " | ".join("—" if v is None else str(v) for v in cells) + " |")
    paths = {s["source_id"]: s["run_dir"] for s in data["sources"]}
    lines.append("")
    for issue in data["issues"]:
        lines.append(f"- `{paths[issue['source_id']]}`：{issue['code']} — {issue['reason']}")
    return "\n".join(lines) + "\n"


def write_contact_records(data, out=None, json_out=None):
    """Validate both destinations before creating either. Never replace user files."""
    text = _markdown(data)
    outputs = []
    for name, payload in ((out, text), (json_out, json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n")):
        if name is None:
            continue
        path = Path(name).resolve()
        if path.exists() or any(path.is_relative_to(s["run_dir"]) for s in data["sources"]):
            raise ValueError(f"不能覆盖文件或写入输入运行目录：{path}")
        if any(path.is_relative_to(other) or other.is_relative_to(path) for other, _ in outputs):
            raise ValueError("--out 与 --json-out 必须指向不同文件")
        outputs.append((path, payload))
    for path, payload in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="utf-8", newline="\n") as f:
            f.write(payload)
    return text
