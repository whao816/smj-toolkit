"""Offline replay of the explicitly named A–C inputs to a C3 report."""
from __future__ import annotations

import json
from pathlib import Path

import yaml

from . import c2, feature_tracking, features, response, series
from .provenance import canonical_json
from .series_input import _PlanLoader, read_response
from .siesta.io import sha

INPUT_SCHEMA = "smj.analysis-report-input.v1"
SCHEMAS = dict(response=response.SCHEMA, series="smj.series.v1", features="smj.features.v1",
               evidence=c2.SCHEMA, tracking=feature_tracking.SCHEMA)


def receipt(data, key, path, *, expected=None, **fields):
    path = Path(path).resolve()
    digest = sha(path) if path.is_file() else None
    if expected is not None and expected != digest:
        raise ValueError(f"hash_mismatch: {key} 与 {path} 不符，请核对版本后重新导出")
    item = dict(evidence_id=key, path=str(path), sha256=digest, **fields)
    data["evidence"].append(item)
    return path


def _read(path, data):
    file = receipt(data, "c3-input", path)
    plan = yaml.load(file.read_text(encoding="utf-8-sig"), Loader=_PlanLoader)
    if not isinstance(plan, dict) or plan.get("schema") != INPUT_SCHEMA:
        raise ValueError(f"{file}: 需要 {INPUT_SCHEMA}")
    allowed = {"schema", "title", *SCHEMAS, *(k+"_sha256" for k in SCHEMAS)}
    if set(plan) - allowed or "response" not in plan:
        raise ValueError("C3 清单需要 response，且只接受已定义的输入和摘要字段")
    title = plan.get("title", "单分子结输运分析")
    if not isinstance(title, str) or not title.strip() or len(title.splitlines()) != 1:
        raise ValueError("title 必须是单行非空字符串")
    data["parameters"].update(manifest=str(file), manifest_sha256=data["evidence"][0]["sha256"],
                              title=title, input_schema=INPUT_SCHEMA)
    paths, docs = {}, {}
    for key, schema in SCHEMAS.items():
        digest = plan.get(key+"_sha256")
        if key not in plan and digest is None:
            continue
        if not isinstance(plan.get(key), str) or not plan[key].strip():
            raise ValueError(f"{key} 需要文件路径")
        if digest is not None and (not isinstance(digest, str) or len(digest) != 64):
            raise ValueError(f"{key}_sha256 需要完整 SHA-256")
        path = (file.parent / plan[key]).resolve()
        if not path.is_file():
            receipt(data, key, path)
            data["issues"].append(dict(code="missing_file", section=key, reason=f"缺少 {key} 文件",
                                       missing_files=[str(path)]))
            continue
        paths[key] = receipt(data, key, path, expected=digest)
        doc = read_response(path) if key == "response" else json.loads(path.read_bytes())
        if not isinstance(doc, dict) or doc.get("schema") != schema or not isinstance(doc.get("parameters"), dict):
            raise ValueError(f"{path}: 需要 {schema} 及其分析参数")
        canonical_json(doc)
        docs[key] = doc
    return paths, docs


def _same(key, current, saved):
    if canonical_json(current) != canonical_json(saved):
        raise ValueError(f"replay_mismatch: {key} 与原始文件重建结果不一致，请重新导出")


def _replay_response(saved):
    p = saved["parameters"]
    roots = [Path(s["run_dir"]) for s in saved["sources"]]
    if not all(r.is_absolute() for r in roots) or len(set(roots)) != len(roots):
        raise ValueError("response.run_dir 需要唯一的绝对路径")
    delta = p["delta_mu_eV"]
    current = response.build_response(roots, checks=p.get("checks"), temperatures_k=p["temperatures_K"],
                                      delta_mu_ev=None if delta == 0 else delta, k_resolved=p["k_resolved"])
    if canonical_json(current) == canonical_json(saved):
        return current, False
    # The spectrum can disappear *after* A3 export. Keep the other sources,
    # but never quote a cached number for a now unverified run.
    _same("response.parameters", current["parameters"], p)
    lost = set()
    for old, new in zip(saved["sources"], current["sources"]):
        if old == new:
            continue
        if old.get("duplicate_of") in lost and dict(old, duplicate_of=new["duplicate_of"]) == new:
            continue  # A surviving copy can become the new first occurrence.
        codes = {i["code"] for i in current["issues"] if i["source_id"] == new["source_id"]}
        if ("missing_file" in codes and old["run_dir"] == new["run_dir"] and new["backend"] is None
                and new["source_id"] != old["source_id"]):
            # state.json itself disappeared. Preserve the *recorded* identity,
            # not a new source inferred from the directory, and never any values.
            for item in current["rows"] + current["issues"]:
                if item["source_id"] == new["source_id"]:
                    item["source_id"] = old["source_id"]
            new.update({k: old[k] for k in ("source_id", "job_id", "backend", "original_verdict")})
            new["identity_status"] = "archived_only"
        if (old["run_dir"] != new["run_dir"] or old["source_id"] != new["source_id"]
                or new["status"] not in ("unavailable", "invalid")
                or not codes.intersection({"missing_file", "hash_mismatch"})):
            _same("response.sources", new, old)
        new["archived_verdict"] = old["original_verdict"]
        new["archived_spectrum_sha256"] = old["spectrum_sha256"]
        lost.add(old["source_id"])
    if not lost:
        _same("response", current, saved)
    for name in ("rows", "checks", "issues", "k_contributions"):
        good = [[r for r in doc.get(name, []) if r["source_id"] not in lost] for doc in (current, saved)]
        _same("response."+name, *good)
    return current, True


def _bind(paths, params, key):
    if key not in paths or params.get(key) != str(paths[key]) or params.get(key+"_sha256") != sha(paths[key]):
        raise ValueError(f"hash_mismatch: {key} 的路径或摘要不同，须显式提供同源输入")


def _archive(data, doc):
    known = {i["evidence_id"] for i in data["evidence"]}
    for s in doc["sources"]:
        if not s.get("run_dir"):
            continue
        root = Path(s["run_dir"]).resolve()
        sid = s["source_id"]
        for item in s["files"]:
            path = (root / item["path"]).resolve()
            if not path.is_relative_to(root):
                raise ValueError(f"{path} 超出输入目录")
            key = f"raw:{sid}:{item['path']}"
            if key not in known:
                receipt(data, key, path, expected=item["sha256"], source_id=sid, job_id=s.get("job_id"))
                known.add(key)


def _orbitals(data, plan):
    roots = {s["source_id"]: Path(s["run_dir"]) for s in data["sections"]["response"]["sources"]}
    for m in plan["members"]:
        sid = m["source_id"]
        root = roots.get(sid)
        if not root:
            continue
        files = []
        if m.get("groups"):
            files.extend(["geometry.in", "basis-indices.out", "mos.aims", "alpha.aims", "beta.aims", "aims.out"])
        if m.get("spin", True):
            if "geometry.in" not in files:
                files.append("geometry.in")
            files.extend(["spin_partition.json", "input_summary.json"])
            if (root / "review.json").is_file():
                receipt(data, f"review:{sid}", root / "review.json", source_id=sid)
        for name in files:
            path = (root / "aims_scf" / name).resolve()
            if not path.is_relative_to(root):
                raise ValueError(f"{name} 超出输入目录")
            if path.is_file():
                receipt(data, f"scf:{sid}:{name}", path, source_id=sid)
        if m.get("pdos_te") and Path(m["pdos_te"]).is_relative_to(root):
            receipt(data, f"pdos-te:{sid}", m["pdos_te"], source_id=sid)


def _replay(key, paths, p, data):
    if key in ("series", "features", "evidence"):
        _bind(paths, p, "response")
    if key in ("series", "evidence"):
        plan = receipt(data, key+"-plan", p["manifest"], expected=p["manifest_sha256"])
        if key == "series":
            return series.build_series(plan)
        cfg = c2.read_manifest(plan)
        _bind(paths, cfg, "response")
        _orbitals(data, cfg)
        if cfg["tracking"]:
            for dep in ("features", "series"):
                if (plan.parent / cfg["tracking"][dep]).resolve() != paths.get(dep):
                    raise ValueError(f"C2 追踪需要同一份 {dep}")
        return c2.build_evidence(plan)
    if key == "features":
        if "series" in p:
            _bind(paths, p, "series")
        return features.build_features(paths["response"], p["windows_eV"], center_ev=p["center_eV"],
                                       epsilon_ev=p["epsilon_eV"], series=p.get("series"))
    for dep in ("series", "features"):
        _bind(paths, p, dep)
    return feature_tracking.build_tracking(paths["features"], paths["series"], kind=p["kind"],
                                           max_shift_ev=p["max_shift_eV"])


def load(data):
    paths, docs = _read(data["parameters"]["manifest"], data)
    if "response" not in docs:
        return paths, docs
    p = docs["response"]["parameters"]
    if "checks" in p:
        receipt(data, "checks-plan", p["checks"], expected=p["checks_sha256"])
    result = data["sections"]
    result["response"], stale = _replay_response(docs["response"])
    rsp = result["response"]
    _archive(data, rsp)
    for i, check in enumerate(rsp["checks"]):
        if check.get("file") and Path(check["file"]).is_absolute():
            receipt(data, f"check:{i}", check["file"], expected=check.get("evidence_sha256"),
                    source_id=check["source_id"])
    for key in ("series", "features", "evidence", "tracking"):
        if key not in docs:
            continue
        if stale:
            data["issues"].append(dict(code="stale_dependency", section=key,
                                       reason=f"原始谱或采集回执缺失或无效，不沿用旧 {key}。请重新导出。"))
            continue
        current = _replay(key, paths, docs[key]["parameters"], data)
        if key == "evidence" and any(
                a["status"] == "ok" and b["status"] == "unavailable"
                for a, b in zip(docs[key]["pdos"], current["pdos"])):
            # A formerly complete orbital file may have been removed or truncated.
            # Do not keep the old projection or its tables. Transport must match.
            for field in ("parameters", "sources", "spin", "transport", "traces"):
                _same(f"evidence.{field}", current[field], docs[key][field])
            data["issues"].append(dict(section=key, code="pdos_unavailable",
                                       reason="原 PDOS 已不可复核，已弃用缓存投影，仅使用当前可核验的数据。"))
        else:
            _same(key, current, docs[key])
        result[key] = current
        if key == "series":
            _archive(data, current)
    return paths, docs


def verify(data):
    for item in data["evidence"]:
        path = Path(item["path"])
        if (sha(path) if path.is_file() else None) != item["sha256"]:
            raise ValueError(f"hash_mismatch: {path} 在分析期间发生变化")
    # Also revalidate the *other* endpoints in A1 k/thickness checks.
    from .siesta.checks import verify_checks
    verify_checks(data["sections"].get("response", {}).get("checks", []))
