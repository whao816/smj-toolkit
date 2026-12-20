"""C3: independent, replayable analysis reports. Not the production run report."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from . import __version__, analysis_inputs, c2, feature_tracking, features, response, series
from .analysis_render import render
from .provenance import canonical_json
from .siesta.io import dump, read_json, sha

SCHEMA = "smj.analysis-report.v1"
MANIFEST_SCHEMA = "smj.analysis-report-manifest.v1"
INPUT_SCHEMA = analysis_inputs.INPUT_SCHEMA
EVIDENCE_LEVELS = {
    "direct_observation": "可直接观察",
    "consistent_with_interpretation": "与解释一致",
    "independent_support": "独立证据支持",
    "not_supported": "证据不足",
}
REQUIREMENTS = {
    "finite_bias": "同一器件正负偏压自洽点、双端电流守恒、低偏斜率与零偏电导校验",
    "eigenchannels": "分能量、分自旋的复透射振幅矩阵或可复核的本征通道分解",
    "local_current": "同一基组与原子映射的 H、S、非平衡格林函数及电流守恒记录",
    "independent_support": "可独立核验的干涉分解、相位信息或针对性扰动对照",
}
_VALIDATORS = dict(response=response.successful, series=series.successful, features=features.successful,
                   evidence=c2.successful, tracking=feature_tracking.successful)
_HANDOFF = {
    "claims": "claim_id claim evidence_level evidence_ids limitations missing_inputs",
    "evidence": "evidence_id path sha256 source_id job_id",
    "limitations": "claim_id limitation",
    "missing_inputs": "input_id source_id path reason",
    "issues": "section source_id member_id code reason fields missing_files",
}


def _tracks(sections):
    traces = sections.get("evidence", {}).get("traces", [])
    if "tracking" in sections:
        if traces and sections["tracking"] != traces[0]:
            raise ValueError("identity_conflict: C2 内嵌追踪与单独追踪不一致")
        return sections["tracking"]
    return traces[0] if traces else {}


def _describe(data):
    sections = data["sections"]
    rsp = sections.get("response", {})
    b3, c1, ev = (sections.get(k, {}) for k in ("series", "features", "evidence"))
    claims = data["claims"]
    missing = data["missing_inputs"]
    counts = Counter()

    def claim(key, text, refs, limits, *, level="direct_observation", gaps=()):
        counts[key] += 1
        uid = key if counts[key] == 1 else f"{key}-{counts[key]}"
        claims.append(dict(claim_id=uid, claim=text, evidence_ids=refs, evidence_level=level,
                           limitations=limits, missing_inputs=list(gaps)))

    for name, doc in sections.items():
        data["issues"].extend(dict(i, section=name) for i in doc["issues"]
                              if name != "evidence" or i not in rsp["issues"])
    for issue in data["issues"]:
        for path in issue.get("missing_files", []):
            missing.append(dict(input_id=f"missing-{len(missing)+1}", source_id=issue.get("source_id"),
                                path=path, reason=issue["reason"]))
    sources = {s["source_id"]: s for s in rsp.get("sources", [])}
    data["sources"] = list(sources.values())
    for s in sources.values():
        sid = s["source_id"]
        if s["status"] in ("invalid", "unavailable") and not any(m["source_id"] == sid for m in missing):
            missing.append(dict(input_id=f"source:{sid}", source_id=sid,
                                path=str(Path(s["run_dir"]) / s.get("spectrum_file", "")),
                                reason="无可用响应，详见逐项诊断"))
    n = rsp.get("summary", {}).get("usable_sources", 0)
    if n:
        claim("response-thermoelectric", f"{n}/{len(sources)} 条来源有可用响应，逐条件数值见热电表。",
              ["response"], ["冻结零偏压谱上的线性响应；数值可用不代表物理判定通过。"])
        for r in rsp["rows"]:
            s = sources[r["source_id"]]
            if (r["channel"] != "total" or r["G_over_G0"] is None or r["delta_mu_eV"] != 0
                    or r["temperature_K"] != s["temperature_K"]):
                continue
            flags = r["reason_codes"] + r["check_flags"]
            claim("conductance", f"{s['source_id'][:12]}（作业 {s['job_id'] or '未记录'}）："
                  f"{r['temperature_K']:g} K、Δμ=0 时 G/G₀ = {r['G_over_G0']:.10g}。",
                  ["response", f"raw:{s['source_id']}:{s['spectrum_file']}"],
                  ["仅限该归档协议和实际接触；原判定：" + (s["original_verdict"] or "未记录") + "。", *flags])
    else:
        claim("response-unavailable", "没有可复核的热电结果。", ["c3-input"],
              ["缺失量不补零。"], level="not_supported", gaps=[m["input_id"] for m in missing])
    if b3:
        summary = b3["summary"]
        claim("series-flow", f"计划 {summary['planned']} 个成员，{summary['flow']['eligible']} 个纳入 "
              f"{summary['group_count']} 组。", ["series", "response"],
              ["只在同协议、同条件组内统计。静态构型数不代表成结概率。"])
        if any(r["mismatch_fields"] for r in b3["rows"]):
            claim("series-protocol-mismatch", "协议或实际接触不符；不生成跨协议 G 比值或谱差异。",
                  ["series"], ["各成员独立结果仍可查看，不能归为纯异构体效应。"])
    if c1:
        resolved = sum(r["status"] == "ok" and r["kind"] in ("peak", "dip") for r in c1["extrema"])
        windows = sum(r["L0_fraction"] is not None for r in c1["windows"])
        claim("features", f"逐来源、通道和能窗记录 {resolved} 个可分辨候选，{windows} 个有效 L₀ 占比。",
              ["features", "response"], ["重叠窗口不累加；峰谷间距不是半高全宽，透射谷不能单独证明干涉。"])
        for r in c1["intervals"]:
            if r["low_eV"] is not None and r["interior_candidates"]:
                sid = r["source_id"]
                claim("candidates", f"{sid[:12]} / {r['channel']}：相对 E_F 的 [{r['low_eV']:g}, "
                      f"{r['high_eV']:g}] eV 内有 {r['interior_candidates']} 个内部候选。",
                      ["features", f"raw:{sid}:{sources[sid]['spectrum_file']}"],
                      ["含可能欠采样的候选，逐点状态和局部步长见 extrema.csv。"])
    if ev:
        if ev["transport"]:
            claim("c2-transport", f"保留 {len(ev['transport'])} 条同源透射谱。", ["evidence", "response"],
                  ["分通道透射不等于本征通道分解。"])
        for p in ev["pdos"]:
            sid = p["source_id"]
            if p["status"] == "unavailable":
                gap = f"pdos:{sid}"
                missing.append(dict(input_id=gap, source_id=sid, path=sources[sid]["run_dir"],
                                    reason="需完整本征向量、基组映射和同一几何及能量参考"))
                claim("c2-pdos-unavailable", f"{sid[:12]}：PDOS 不可用，不能据此推断轨道贡献。",
                      ["evidence"], ["缺证据不等于无贡献。"], level="not_supported", gaps=[gap])
            elif p["status"] == "ok":
                claim("c2-pdos", f"{sid[:12]}：同一 E−E_F 网格上有分组 PDOS，σ={p['sigma_eV']:g} eV。",
                      ["evidence"], ["系数平方投影，未作重叠修正；能量重合不证明轨道归因。"])
        collected = {(item["source_id"], item["path"]) for item in ev["sidecars"] if item["collected"]}
        for s in ev["spin"]:
            if s.get("partition_status") == "ok" and s["partition"].get("localized_antiparallel") is True:
                sid = s["source_id"]
                if not all((sid, "aims_scf/" + name) in collected for name in ("geometry.in", "spin_partition.json")):
                    gap = "partition-receipt:" + sid
                    missing.append(dict(input_id=gap, source_id=sid, path=sources[sid]["run_dir"],
                                        reason="缺少同一次 SCF 的几何与自旋分区采集摘要"))
                    claim("local-spin-unverified", f"{sid[:12]}：分区与 SCF 的对应关系未核实。",
                          ["evidence"], ["不据此归因分子局域自旋。"], level="not_supported", gaps=[gap])
                    continue
                claim("local-spin", f"{s['source_id'][:12]}：分区磁矩与局部反平行排列一致。",
                      ["evidence", f"scf:{sid}:spin_partition.json", f"scf:{sid}:geometry.in"],
                      ["分区方法、接触自旋极化也会影响局部磁矩，不确定多体态。"],
                      level="consistent_with_interpretation")
    tracking = _tracks(sections)
    if tracking:
        ref = "tracking" if "tracking" in sections else "evidence"
        if ref == "evidence":
            data["issues"].extend(dict(i, section="tracking") for i in tracking["issues"])
        for track in tracking["tracks"]:
            pts = track["points"]
            if track["status"] != "complete":
                data["issues"].append(dict(section="tracking", code="tracking_interrupted",
                                           reason=track["track_id"]+"："+", ".join(track["break_reasons"])))
            elif len(pts) >= 3 and b3.get("structure") and (
                    max(p["energy_eV"] for p in pts)-min(p["energy_eV"] for p in pts)
                    > max(p["local_step_eV"] for p in pts)):
                claim(track["track_id"], "候选位置变化超过一个局部网格步长，与结构变化伴随的谱移动一致。",
                      [ref, "features", "series"], ["接触重排或能级对齐变化也可产生该现象；不证明因果或轨道连续。"],
                      level="consistent_with_interpretation")
    data["limitations"] = [dict(claim_id=c["claim_id"], limitation=text)
                           for c in claims for text in c["limitations"]]
    fatal = any(i["code"] in {"hash_mismatch", "identity_conflict", "invalid_input", "unknown_source",
                              "tracking_invalid", "k_data_invalid"} for i in data["issues"])
    fatal |= any(r["status"] == "invalid" for doc in sections.values() for r in doc.get("rows", []))
    partial = fatal or bool(missing) or any(not _VALIDATORS[k](v, True) for k, v in sections.items())
    partial |= bool(tracking and not feature_tracking.successful(tracking, True))
    data["summary"] = dict(status="unavailable" if not n else "partial" if partial else "ok",
                           invalid=bool(fatal), usable_sources=n, source_count=len(sources),
                           claim_count=len(claims), missing_input_count=len(missing), issue_count=len(data["issues"]))


def _sidecars(key, doc):
    if key == "response":
        return ["response.csv"] + (["k_contributions.csv"] if "k_contributions" in doc else [])
    if key == "features":
        return [name+".csv" for name in features._COLUMNS]
    if key == "series":
        product = doc["summary"].get("analysis", {}).get("product")
        return ["members.csv", "groups.csv"] + ([product+".csv"] if product else [])
    if key == "evidence":
        return ["rows.csv", "transport.csv", "pdos.csv", "spin.csv"]
    return []


def build_analysis_report(path, *, plot=False):
    data = dict(schema=SCHEMA, tool_version=__version__, parameters=dict(manifest=str(path), plot=plot, render_revision=2),
                sections={}, evidence=[], claims=[], issues=[], missing_inputs=[], figures=[], tables=[],
                capabilities={k: dict(available=False, required=v) for k, v in REQUIREMENTS.items()})
    paths, docs = analysis_inputs.load(data)
    for name, doc in data["sections"].items():
        if doc != docs[name]:
            continue  # Do not reuse a cached CSV after the raw input was lost.
        for filename in _sidecars(name, doc):
            file = paths[name].with_name(filename)
            if file.is_file():
                analysis_inputs.receipt(data, f"table:{name}/{filename}", file)
    _describe(data)
    analysis_inputs.verify(data)
    return data


def successful(data, strict=False):
    stats = data["summary"]
    return not stats["invalid"] and stats["status"] in (("ok",) if strict else ("ok", "partial"))


def _csv(path, rows, fields):
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: canonical_json(v) if isinstance(v, (dict, list)) else v
                             for k, v in row.items()})


def _tables(data, folder):
    """Reuse the upstream column order, units and float formatting."""
    for name, doc in data["sections"].items():
        if name not in analysis_inputs.SCHEMAS:
            raise ValueError(f"table_mismatch: 未知报告分节 {name}")
        root = folder / name
        root.mkdir()
        if name == "response":
            response._write_csv(doc, root / "response.csv")
            _csv(root / "checks.csv", doc["checks"],
                 "source_id temperature_K delta_mu_eV axis metric status requested observed tolerance reason file evidence_sha256".split())
            if "k_contributions" in doc:
                _csv(root / "k_contributions.csv", doc["k_contributions"], response.K_FIELDS)
        elif name == "series":
            series._tables(root, doc)
        elif name == "features":
            for key in features._COLUMNS:
                features._write_table(root, key, doc[key])
            _csv(root / "curves.csv", doc["curves"],
                 "source_id job_id channel group_id member_id energy_eV transmission".split())
        elif name == "evidence":
            for key in ("rows", "transport", "pdos", "spin"):
                c2._table(root / f"{key}.csv", doc[key])
    tracks = _tracks(data["sections"])
    if tracks:
        rows = [dict(p, track_id=t["track_id"], status=t["status"], break_reasons=t["break_reasons"])
                for t in tracks["tracks"] for p in t["points"]]
        _csv(folder / "tracks.csv", rows,
             "track_id source_id member_id frame coordinate energy_eV local_step_eV match_error_eV status break_reasons".split())
    for item in data["evidence"]:
        key = item["evidence_id"]
        if not key.startswith("table:"):
            continue
        section, _, filename = key[6:].partition("/")
        if (section not in data["sections"] or filename not in _sidecars(section, data["sections"][section])
                or sha(folder / section / filename) != item["sha256"]):
            raise ValueError(f"table_mismatch: {item['path']} 与对应 JSON 再导出不一致")
    for name, fields in _HANDOFF.items():
        _csv(folder / (name.replace("_", "-")+".csv"), data[name], fields.split())
    data["tables"] = [f.relative_to(folder).as_posix() for f in sorted(folder.rglob("*.csv"))]


def _guard(data, target):
    roots = {Path(s["run_dir"]).resolve() for doc in data["sections"].values()
             for s in doc.get("sources", []) if s.get("run_dir")}
    for check in data["sections"].get("response", {}).get("checks", []):
        roots.update(Path(p).resolve() for p in check.get("endpoints", {}).values())
        roots.update(Path(s["run_dir"]).resolve() for s in check.get("sources", {}).values())
    if any(target.is_relative_to(Path(item["path"])) for item in data["evidence"]):
        raise ValueError(f"--out 与输入文件冲突：{target}")
    if any(target.is_relative_to(root) for root in roots) or any(
            (p / "state.json").is_file() for p in target.parents):
        raise ValueError(f"--out 不能位于输入运行目录中：{target}")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ValueError(f"--out 必须是新目录或空目录：{target}")


def _inventory(folder):
    return [dict(path=p.relative_to(folder).as_posix(), sha256=sha(p), bytes=p.stat().st_size)
            for p in sorted(folder.rglob("*")) if p.is_file() and p != folder / "manifest.json"]


def verify_bundle(out):
    """Check a delivered directory against the original inputs and its output manifest."""
    folder = Path(out)
    manifest = read_json(folder / "manifest.json")
    if manifest.get("schema") != MANIFEST_SCHEMA or manifest["artifacts"] != _inventory(folder):
        raise ValueError("hash_mismatch: 交接文件缺失或摘要不符")
    data = read_json(folder / "analysis.json")
    if (data["schema"] != SCHEMA or manifest["inputs"] != data["evidence"]
            or manifest["summary"] != data["summary"]):
        raise ValueError("manifest_mismatch: 来源或统计不一致")
    outputs = {a["path"]: a["sha256"] for a in manifest["artifacts"]}
    if set(data["tables"]) != {p for p in outputs if p.endswith(".csv")}:
        raise ValueError("table_mismatch: 表格清单不一致")
    # A refreshed manifest alone cannot establish that a CSV still represents
    # analysis.json. Reuse the exporters, never write into the delivered bundle.
    with TemporaryDirectory(prefix="smj-tables-") as tmp:
        rebuilt = dict(data)
        _tables(rebuilt, Path(tmp))
        if (rebuilt["tables"] != data["tables"]
                or any(sha(Path(tmp) / p) != outputs[p] for p in rebuilt["tables"])):
            raise ValueError("table_mismatch: 交接表与 analysis.json 再导出不一致")
    if (folder / "report.md").read_text(encoding="utf-8") != render(data, EVIDENCE_LEVELS):
        raise ValueError("report_mismatch: 报告正文和数据不一致")
    ids = {r["evidence_id"] for r in data["evidence"]}
    if len(ids) != len(data["evidence"]):
        raise ValueError("重复 evidence_id")
    for item in data["claims"] + data["figures"]:
        if not item["evidence_ids"] or not set(item["evidence_ids"]) <= ids:
            raise ValueError("未解析的证据引用")
    gaps = {m["input_id"] for m in data["missing_inputs"]}
    for claim in data["claims"]:
        level = claim["evidence_level"]
        if level not in EVIDENCE_LEVELS or level == "independent_support" or not set(claim["missing_inputs"]) <= gaps:
            raise ValueError("未核验的证据等级或缺口")
        if level == "consistent_with_interpretation" and not set(claim["evidence_ids"]) & {"evidence", "series"}:
            raise ValueError("单独标量谱不能提升解释等级")
    sources = {s["source_id"]: s for s in data["sources"]}
    for f in data["figures"]:
        if not set(f["table_paths"]) <= set(data["tables"]) or outputs.get(f["path"]) != f["sha256"]:
            raise ValueError("figure_mismatch: 图或表中断")
        expected = []
        for sid in f["source_ids"]:
            s = sources[sid]
            expected.append(dict(source_id=sid, path=str(Path(s["run_dir"]) / s["spectrum_file"]),
                                 sha256=s["spectrum_sha256"], job_id=s["job_id"]))
        if (expected != f["spectra"] or f["job_ids"] != [s["job_id"] for s in expected]
                or any(data["sections"][k]["parameters"] != v for k, v in f["parameters"].items())):
            raise ValueError("figure_mismatch: 图与原谱、作业或参数不一致")
    analysis_inputs.verify(data)
    return data


def export_analysis_report(data, out, *, plot=None):
    target = Path(out).resolve()
    _guard(data, target)
    analysis_inputs.verify(data)
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".smj-analysis-", dir=target.parent) as temp:
        folder = Path(temp) / "bundle"
        folder.mkdir()
        doc = dict(data, parameters=data["parameters"].copy(), figures=[])
        _tables(doc, folder)
        if plot is not None:
            doc["parameters"]["plot"] = plot
        if doc["parameters"]["plot"] and doc["summary"]["usable_sources"]:
            from .analysis_plot import plot_report
            plot_report(doc, folder, _tracks(doc["sections"]))
        dump(folder / "analysis.json", doc)
        (folder / "report.md").write_text(render(doc, EVIDENCE_LEVELS), encoding="utf-8", newline="\n")
        dump(folder / "manifest.json", dict(schema=MANIFEST_SCHEMA, tool_version=__version__,
                                            inputs=doc["evidence"], artifacts=_inventory(folder), summary=doc["summary"]))
        if verify_bundle(folder) != doc:
            raise ValueError("analysis.json 写入校验失败")
        if target.exists():
            target.rmdir()
        folder.rename(target)
    return target


def build_report(path, *, out=None, plot=False, strict=False):
    data = build_analysis_report(path, plot=plot)
    target = None
    if out is not None:
        target = export_analysis_report(data, out)
        data = read_json(target / "analysis.json")
    return dict(data, out=str(target) if target else None, ok=successful(data, strict))


export = export_analysis_report
