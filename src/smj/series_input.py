"""Strict, local series plans and replay of just the selected response points."""
from __future__ import annotations

from collections import Counter, defaultdict
import json
import math
from pathlib import Path

import yaml

from . import response
from .contact_records import build_contact_records
from .errors import SmjError
from .provenance import canonical_json, sha256_text
from .response_input import Archive, InputError, verify_files, verify_inputs
from .siesta.checks import load_requests
from .siesta.io import sha
from .state import RunState, electronic_stages


class _PlanLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        result = super().construct_mapping(node, deep)
        if len(result) != len(node.value):
            raise ValueError("清单键重复，不能覆盖已有声明")
        return result


def _text(x):
    return isinstance(x, str) and bool(x.strip())


def _number(x):
    return type(x) in (float, int) and math.isfinite(x)


def _atom_ids(ids):
    return (isinstance(ids, list) and all(type(x) is int and x > 0 for x in ids)
            and len(ids) == len(set(ids)))


def _analysis(plan):
    """Only an explicit, axis-specific request adds B3 products to B2."""
    members, axis = plan["members"], plan["axis"]
    fields = {"pair": "isomer", "length_unit": "length", "length_definition": "length",
              "torsion_atoms": "torsion", "reference_planes": "displacement"}
    for key, expected in fields.items():
        if key in plan and axis != expected:
            raise ValueError(f"{key} 只适用于 axis: {expected}")
    if "pair" in plan:
        pair = plan["pair"]
        if (not isinstance(pair, dict) or set(pair) != {"numerator", "denominator"}
                or not all(_text(x) for x in pair.values()) or pair["numerator"] == pair["denominator"]):
            raise ValueError("pair 需要不同的字符串 numerator 和 denominator")
        if any("pair_id" not in m or m["value"] not in pair.values() for m in members):
            raise ValueError("定向配对要求逐行提供 pair_id 和与方向相符的 value")
    if "length_unit" in plan or "length_definition" in plan:
        unit = plan.get("length_unit")
        if not _text(plan.get("length_definition")) or unit not in ("nm", "Å", "angstrom", "repeat"):
            raise ValueError("拟合须声明同一 length_definition 和 length_unit（nm、Å、angstrom 或 repeat）")
        for m in members:
            value = m["value"]
            if not _number(value) or value <= 0 or (unit == "repeat" and not float(value).is_integer()):
                raise ValueError("长度 value 必须为有限正数；repeat 要求整数")
    if "torsion_atoms" not in plan and "reference_planes" not in plan:
        if any("frame" in m for m in members):
            raise ValueError("frame 需要 torsion_atoms 或 reference_planes")
        return
    frames = [m.get("frame") for m in members]
    if not all(type(f) is int and f >= 0 for f in frames) or len(set(frames)) != len(frames):
        raise ValueError("结构响应需要逐行给出唯一非负整数 frame")
    if axis == "torsion":
        ids = plan["torsion_atoms"]
        if not _atom_ids(ids) or len(ids) != 4:
            raise ValueError("torsion_atoms 需要四个不同的器件原子编号，1 起始")
    else:
        ref = plan["reference_planes"]
        if (not isinstance(ref, dict) or set(ref) != {"left", "right", "normal", "reference_frame"}
                or not all(_atom_ids(ref[k]) and len(ref[k]) >= 3 for k in ("left", "right"))
                or set(ref["left"]) & set(ref["right"]) or type(ref["reference_frame"]) is not int
                or ref["reference_frame"] not in frames):
            raise ValueError("reference_planes 需指定左右各至少三个不同金属原子、法向和有效 reference_frame")
        normal = ref["normal"]
        if (not isinstance(normal, list) or len(normal) != 3 or not all(_number(x) for x in normal)
                or not 0 < math.hypot(*normal) < math.inf):
            raise ValueError("normal 必须为有限、非零、左指向右的三分量法向")


def _validate(plan):
    required = {"schema", "axis", "members", "temperature_K", "delta_mu_eV"}
    optional = {"response", "response_sha256", "reference_source_id", "contact_tolerance_A",
                "contact_variables", "pair", "length_definition", "length_unit", "torsion_atoms", "reference_planes"}
    if (not isinstance(plan, dict) or not required <= plan.keys() <= required | optional
            or plan["schema"] != "smj.series-input.v1"):
        raise ValueError("需要 smj.series-input.v1 和有效字段；长度定义与单位只能在清单顶层声明")
    if plan["axis"] not in ("isomer", "length", "torsion", "displacement", "contact"):
        raise ValueError("axis 必须是 isomer / length / torsion / displacement / contact")
    for key in ("temperature_K", "delta_mu_eV", "contact_tolerance_A"):
        if key in plan and (not _number(plan[key]) or (key != "delta_mu_eV" and plan[key] < 0)):
            raise ValueError(f"{key} 要求有限数值；温度及距离容差不能为负")
    for key in ("response", "response_sha256", "reference_source_id"):
        if key in plan and not _text(plan[key]):
            raise ValueError(f"{key} 应为非空字符串")
    variables = plan.get("contact_variables", [])
    allowed = {f"{side}.{key}" for side in ("left", "right")
               for key in ("nearest_distance_A", "coordination", "site", "motif", "height_A",
                           "tip_direction", "distance_A")}
    if (not isinstance(variables, list) or not all(_text(v) and v in allowed for v in variables)
            or len(set(variables)) != len(variables) or bool(variables) != (plan["axis"] == "contact")):
        raise ValueError("仅 contact 轴需要非空、逐侧声明的 contact_variables，不可放开化学态或约束")
    members = plan["members"]
    if not isinstance(members, list) or not members:
        raise ValueError("members 需要至少一条计划记录")
    for i, m in enumerate(members):
        labels = {"source_id", "run_dir", "member_id", "pair_id"}
        if (not isinstance(m, dict) or m.keys() - labels - {"value", "anchor_ids", "frame"}
                or len(m.keys() & {"source_id", "run_dir"}) != 1
                or not all(_text(m[k]) for k in m.keys() & labels)
                or not (_text(m.get("value")) or _number(m.get("value")))):
            raise ValueError(f"members[{i}] 需要 value 和唯一的 source_id 或 run_dir；标识须为字符串")
        if "anchor_ids" in m:
            ids = m["anchor_ids"]
            if (not isinstance(ids, list) or len(ids) != 2 or ids[0] == ids[1]
                    or not all(type(a) is int and a >= 1 for a in ids)):
                raise ValueError(f"members[{i}].anchor_ids 需要原分子 [左, 右] 两个不同正整数")
    _analysis(plan)
    ids = {m["source_id"] for m in members if "source_id" in m}
    if "reference_source_id" in plan and plan["reference_source_id"] not in ids:
        raise ValueError("reference_source_id 必须指向清单中的响应来源")
    if "response" not in plan and (ids or "response_sha256" in plan):
        raise ValueError("使用 source_id 或 response_sha256 时必须指定 response")


def read_plan(path):
    path = Path(path).resolve()
    digest = sha(path)
    plan = yaml.load(path.read_text(encoding="utf-8-sig"), Loader=_PlanLoader)
    _validate(plan)
    members = plan.pop("members")
    counts = Counter()
    for m in members:
        if "run_dir" in m:
            m["run_dir"] = str((path.parent / m["run_dir"]).resolve())
        if "member_id" not in m:
            key = sha256_text(canonical_json(m))[:16]
            counts[key] += 1
            m["member_id"] = f"{key}-{counts[key]}"
    if len({m["member_id"] for m in members}) != len(members):
        raise ValueError("member_id 不能重复")
    plan.pop("schema")
    plan.update(manifest=str(path), manifest_sha256=digest, channel="total")
    doc = dict(sources=[], rows=[], checks=[], parameters={})
    if "response" in plan:
        file = (path.parent / plan["response"]).resolve()
        digest = sha(file)
        if plan.get("response_sha256", digest) != digest:
            raise ValueError(f"hash_mismatch: {file} 与 response_sha256 不符，请核对响应版本")
        doc = read_response(file)
        plan.update(response=str(file), response_sha256=digest)
    return plan, sorted(members, key=lambda m: m["member_id"]), doc


def read_response(file):
    """Shared schema and unit guard for consumers of an offline response."""
    doc = json.loads(Path(file).read_bytes())
    canonical_json(doc)  # Reject non-finite numbers, including overflowing JSON exponents.
    if (not isinstance(doc, dict) or doc.get("schema") != response.SCHEMA
            or not isinstance(doc.get("parameters"), dict) or doc.get("units") != response.UNITS
            or doc["parameters"].get("frozen_spectrum") is not True
            or doc["parameters"].get("G0_S") != response.G0_S
            or any(not isinstance(doc.get(k), list) or not all(
                isinstance(r, dict) and _text(r.get("source_id")) for r in doc[k])
                   for k in ("sources", "rows", "checks"))):
        raise ValueError(f"{file}: 需要 smj.response.v1 响应表和原始单位")
    return doc


def _selected(rows, p):
    return [r for r in rows if r.get("temperature_K") == p["temperature_K"]
            and r.get("delta_mu_eV") == p["delta_mu_eV"]]


def _bind(s, saved, rows, checks, p, upstream):
    """Recheck receipts and total point, never evaluate a condition absent from A3."""
    root = Path(saved["run_dir"]).resolve()
    verify_files(root, saved["files"])
    invalid = [r for r in rows if r.get("status") == "invalid"]
    if invalid:
        raise InputError(invalid[0]["reason_codes"][0], "上游响应无效，先核对 response.json 的 issues")
    totals = [r for r in _selected(rows, p) if r.get("channel") == "total"]
    if len(totals) > 1:
        raise InputError("identity_conflict", "同一来源与条件的 total 响应重复")
    if not saved.get("spectrum_sha256"):
        if totals and totals[0]["status"] != "unavailable":
            raise InputError("hash_mismatch", "有效响应缺少主谱摘要，需重新导出")
        return
    archive = Archive(root)
    spectrum = archive.load(k_resolved=upstream["k_resolved"])
    for key, actual in archive.info.items():
        if key not in ("check_flags", "duplicate_of", "k_status", "k_reason") and saved.get(key) != actual:
            raise InputError("identity_conflict", f"response.json 来源字段 {key} 与归档不一致")
    # B1 may already have rejected the geometry, leaving its identity fields
    # unset. Preserve that rejection separately from A3's terminal receipts.
    for key in ("geometry_sha256", "protocol_sha256", "run_spec_sha256", "molecule_sha256", "chain_status"):
        if s["status"] in ("ok", "partial") and s.get(key) != saved.get(key):
            raise InputError("identity_conflict", f"接触记录与响应的 {key} 不符")
    s.update({k: archive.info.get(k) for k in (
        "temperature_K", "original_verdict", "verdict_source", "spectrum_sha256", "spectrum_file",
        "results_sha256", "metadata_sha256", "hash_status", "spin_convention", "collected_stages",
        "geometry_sha256", "protocol_sha256", "molecule_sha256", "run_spec_sha256")})
    if not totals:
        return
    requests = None
    if "checks" in upstream and saved["backend"] == "transiesta":
        path = Path(upstream["checks"])
        if sha(path) != upstream["checks_sha256"]:
            raise InputError("hash_mismatch", f"{path} 检查清单已变化")
        p.update(checks=str(path), checks_sha256=upstream["checks_sha256"])
        requests = [r for r in load_requests(path) if root in (
            r.get("refined"), r.get("variant"), r.get("reference"))]
    t, delta = totals[0]["temperature_K"], totals[0]["delta_mu_eV"]
    if not _number(t) or not _number(delta):
        raise InputError("invalid_input", "响应行温度和 Δμ 必须是有限数值")
    points, actual_checks, _, _ = response.evaluate_point(spectrum, t, delta, requests)
    if points[0] != totals[0] or actual_checks != _selected(checks, p):
        raise InputError("response_mismatch", "所选 total 行或数值证据与原谱复核不符，请重新导出响应")
    s.update(point=points[0], checks=actual_checks,
             energy_grid_sha256=sha256_text(canonical_json(spectrum.energy_eV.tolist())))


def collect(p, members, doc):
    """Bind explicit members only. A run_dir entry is always geometry-only."""
    index = {k: defaultdict(list) for k in ("sources", "rows", "checks")}
    for key, mapping in index.items():
        for item in doc[key]:
            mapping[item["source_id"]].append(item)
    sources = {}
    for m in sorted(members, key=lambda m: "run_dir" in m):
        sid = m.get("source_id")
        if sid in sources:
            continue
        matches = index["sources"][sid]
        saved = matches[0] if matches else {}
        root = m.get("run_dir") or saved.get("run_dir")
        if not root:
            sources[sid] = dict(source_id=sid, run_dir=None, backend=None, job_id=None, files=[],
                                original_verdict=None, chain_status="unknown", protocol_sha256=None,
                                geometry_sha256=None, spectrum_sha256=None, contact={}, checks=[])
            if matches:
                sources[sid]["binding_error"] = ["identity_conflict", "响应来源缺少运行路径"]
            continue
        if not _text(root) or not Path(root).is_absolute():
            raise ValueError(f"{sid}: 响应中的 run_dir 必须是绝对路径")
        records = build_contact_records([root])
        contact = records["sources"][0]
        if sid is None:
            sid = contact["source_id"]
            m["source_id"] = sid
            if sid in sources:
                continue
        s = dict(contact, source_id=sid, contact=records["rows"][0], contact_issues=records["issues"],
                 contact_hash_status=contact["hash_status"], checks=[])
        if contact["chain_status"] == "partial":
            state = RunState.load(Path(root) / "state.json")
            s["failed_stages"] = [k for k in electronic_stages(state.backend) if state.is_failed(k)]
        sources[sid] = s
        if not saved:
            continue
        try:
            if len(matches) != 1:
                raise InputError("identity_conflict", "response.json 中 source_id 重复")
            files = {f["path"]: f for f in contact["files"] + saved["files"]}
            if contact["source_id"] != sid:
                raise InputError("identity_conflict", "运行路径、后端或作业号不一致，请重新导出响应")
            _bind(s, saved, index["rows"][sid], index["checks"][sid], p, doc["parameters"])
            s["files"] = [files[k] for k in sorted(files)]
        except (OSError, SmjError, KeyError, ValueError, TypeError, ArithmeticError, IndexError) as exc:
            s["binding_error"] = [getattr(exc, "code", "invalid_input"), str(exc)]
    return [sources[k] for k in sorted(sources)]
