"""Reader-facing tables from the same verified objects as the C3 CSVs."""
from __future__ import annotations

from html import escape


def _cell(x):
    if x is None or x == []:
        return "—"
    if isinstance(x, float):
        return f"{x:.10g}"
    if isinstance(x, list):
        return ", ".join(map(_cell, x))
    return escape(str(x)).replace("|", "\\|").replace("\n", " ").replace("\r", " ")


def _table(lines, title, header, rows):
    def row(values):
        return "| " + " | ".join(map(_cell, values)) + " |"

    lines.extend([f"### {title}", "", row(header), row(["---"] * len(header))])
    lines.extend(row(r) for r in rows)
    lines.append("")


def _series(lines, doc, label):
    p = doc["parameters"]
    lines.extend(["## 构型与协议", "", f"研究轴：{p['axis']}，{p['temperature_K']:g} K，"
                  f"Δμ = {p['delta_mu_eV']:g} eV。只比较同组 total；静态点数不是成结概率。", "",
                  " · ".join(f"{k}: {v}" for k, v in doc["summary"]["flow"].items()), ""])
    _table(lines, "成员去向", ["成员", "来源", "组", "去向", "不一致字段", "原因"],
           ((m["member_id"], label(m["source_id"]), (m["group_id"] or "")[:12] or None,
             m["destination"], m["mismatch_fields"], m["reason_codes"]) for m in doc["rows"]))
    if doc["groups"]:
        _table(lines, "同协议统计", ["组", "后端", "几何", "n", "G–S 联合点", "log₁₀(G/G₀) 中位数"],
               ((g["group_id"][:12], g["backend"], g["geometry_kind"], g["n"], g["G_S_joint"]["n"],
                 g["log10_G_over_G0"]["median"]) for g in doc["groups"]))
    if "structure" in doc:
        _table(lines, "最终几何与响应", ["成员", "帧", "段", "坐标", "单位", "G/G₀", "S (μV/K)", "断点或限制"],
               ((r["member_id"], r["frame"], r["segment_id"], r["coordinate"], r["coordinate_unit"],
                 r["G_over_G0"], r["S_uV_per_K"], r["reason_codes"]) for r in doc["structure"]))
    if "pairs" in doc:
        direction = f"{p['pair']['numerator']} / {p['pair']['denominator']}"
        _table(lines, "定向配对", ["配对", "组", direction, "Δlog₁₀", "限制"],
               ((r["pair_id"], (r["group_id"] or "")[:12], r["ratio"], r["delta_log10"], r["reason_codes"])
                for r in doc["pairs"]))
        lines.extend([f"分层排序：{doc['summary']['analysis']['conclusion']}。", ""])
    if "fits" in doc:
        _table(lines, f"长度拟合：{_cell(p['length_definition'])}（{p['length_unit']}）",
               ["组", "不同长度数", "下限", "上限", "β", "单位", "自由度", "低自由度", "限制"],
               (((f["group_id"] or "")[:12], f["n_lengths"], f.get("length_min"), f.get("length_max"),
                 f["beta"], f.get("beta_unit"), f.get("dof"), f.get("low_dof"), f["reason_codes"]) for f in doc["fits"]))


def render(data, levels):
    revision = data["parameters"].get("render_revision", 1)
    if revision not in (1, 2):
        raise ValueError("report_mismatch: 未知报告版式")
    current = revision == 2
    temperature = "温度 (K)" if current else "K"
    sections = data["sections"]
    rsp = sections.get("response", {})
    stats = data["summary"]
    labels = {s["source_id"]: f"R{i:02}" for i, s in enumerate(data["sources"], 1)}

    def label(sid):
        return labels.get(sid, sid)

    lines = [f"# {_cell(data['parameters']['title'])} · smj-toolkit", "",
             f"**交付状态：{stats['status']}** ｜ 可用来源 {stats['usable_sources']}/{stats['source_count']} "
             f"｜ 输入缺口 {stats['missing_input_count']} ｜ 诊断 {stats['issue_count']}", "",
             "状态只描述数据交付，不改写历史物理判定。各来源独立列示，未分组不作跨协议比较。"
             "空缺以 — 表示，不是零。", ""]
    if rsp:
        _table(lines, "来源与原判定", ["编号", "来源 ID（前 12 位）", "作业", "后端", "采集", "原判定", "数据", "主谱 SHA-256（前 12 位）"],
               ((label(s["source_id"]), s["source_id"][:12], s["job_id"], s["backend"], s["chain_status"],
                 s["original_verdict"], s["status"], (s["spectrum_sha256"] or "")[:12] or None) for s in data["sources"]))
        lines.extend(["## 热电响应", "", "零偏压冻结谱，G₀ = 2e²/h。Δμ 相对原 E_F，不是门电压。"
                      "分自旋 G 是对总 G 的贡献；ZTₑ 不含声子。", ""])
        if current:
            lines.extend(["T(E_F) 与 T(μ) 分别取原费米能与偏移后的化学势；有限温度电导取热窗口积分，"
                          "不是单点透射。双自旋时 total 透射为两列均值，单列按 e²/h 计入电导。", "",
                          "正温且矩可用时，Lₙ 为透射按 −∂f/∂E 加权的 (E−μ)ⁿ 矩（能量用 eV）。"
                          "总量由 total 的矩计算：G/G₀ = L₀，S = −10⁶ L₁/(T L₀) μV/K，"
                          "Kₑ = 10¹² G₀ (L₂−L₁²/L₀)/T pW/K（G₀ 用 S）。"
                          "不直接平均分自旋 S 或相加分自旋开路热导。", ""])
        _table(lines, "逐条件结果", ["来源", "通道", temperature, "Δμ (eV)", "T(E_F)",
                                    *(["T(μ)"] if current else []), "G/G₀", "S (μV/K)",
                                    "Kₑ (pW/K)", "ZTₑ", "状态", "限制和检查"],
               ((label(r["source_id"]), r["channel"], r["temperature_K"], r["delta_mu_eV"], r["T_EF"],
                 *([r["T_mu"]] if current else []),
                 r["G_over_G0"], r["S_uV_per_K"], r["k_e_pW_per_K"], r["ZT_electronic"], r["status"],
                 r["reason_codes"]+r["check_flags"]) for r in rsp["rows"]))
        checks = [r for r in rsp["checks"] if r["requested"] or r["status"] in ("failed", "invalid")]
        if checks:
            _table(lines, "请求及异常检查（相对变化为无量纲小数）", ["来源", temperature, "Δμ (eV)", "检查", "观测", "容差", "状态"],
                   ((label(r["source_id"]), r["temperature_K"], r["delta_mu_eV"], r["axis"], r.get("observed"),
                     r.get("tolerance"), r["status"]) for r in checks))
        lines.extend(["完整记录见 [checks.csv](response/checks.csv)。单项通过不能抵消其他失败；"
                      "高阶矩未独立核验时不能声称其收敛。", ""])
    if "series" in sections:
        _series(lines, sections["series"], label)
    if "features" in sections:
        c1 = sections["features"]
        lines.extend(["## 谱特征", "", "能量相对原 E_F（eV）。A 只衡量谱不对称，不是整流比。", ""])
        _table(lines, "谱不对称", ["来源", "通道", "E₀−E_F", "ε", "A", "状态"],
               ((label(r["source_id"]), r["channel"], r["center_eV"], r["epsilon_eV"], r["A"],
                 r["asymmetry_status"]) for r in c1["rows"]))
        bounds = ["Δμ (eV)", "下限 (eV)", "上限 (eV)"] if current else ["Δμ", "下限", "上限"]
        _table(lines, "热窗口贡献", ["来源", "通道", temperature, *bounds, "内部候选", "L₀ 占比", "检查"],
               ((label(w["source_id"]), w["channel"], w["temperature_K"], w["delta_mu_eV"], w["low_eV"],
                 w["high_eV"], w["interior_candidates"], w["L0_fraction"], w["check_flags"]) for w in c1["windows"]))
    ev = sections.get("evidence", {})
    if ev:
        _table(lines, "PDOS 与自旋（无分区时不定位局域自旋）", ["来源", "PDOS", "σ (eV)", "自旋列", "P(E_F)", "分区"],
               ((label(p["source_id"]), p["status"], p["sigma_eV"] if p["status"] == "ok" else None,
                 s["channel_count"], s.get("polarization", {}).get("P_EF"), s.get("partition_status"))
                for p, s in zip(ev["pdos"], ev["spin"])))
        _table(lines, "逐条件自旋极化", ["来源", "T (K)", "Δμ (eV)", "P(L₀)", "电导重构"],
               ((label(s["source_id"]), p["temperature_K"], p["delta_mu_eV"], p["P_L0"], p["reconstruction"])
                for s in ev["spin"] for p in s.get("polarization_by_condition", [])))
    for trace in [sections["tracking"]] if "tracking" in sections else ev.get("traces", []):
        _table(lines, "特征追踪（不跨断点）", ["轨迹", "状态", "实测坐标 → 候选能量 (eV)", "中断原因"],
               ((t["track_id"], t["status"], [f"{p['coordinate']:.5g} → {p['energy_eV']:.5g}" for p in t["points"]],
                 t["break_reasons"]) for t in trace["tracks"]))
    if data["figures"]:
        lines.extend(["## 图与数值表", ""])
    for f in data["figures"]:
        tables = " · ".join(f"[{t}]({t})" for t in f["table_paths"])
        lines += [f"![{f['kind']}]({f['path']})", "",
                  f"{f['figure_id']} ｜ 来源 {_cell([label(s) for s in f['source_ids']])} ｜ "
                  f"作业 {_cell(f['job_ids'])} ｜ {tables}", ""]
    lines += ["## 结论与证据等级", ""]
    for key, text in levels.items():
        lines.extend([f"### {text}", ""])
        claims = [x for x in data["claims"] if x["evidence_level"] == key]
        if not claims:
            lines += ["本次未启用。", ""]
        for c in claims:
            lines.extend([f"- **{c['claim_id']}**：{_cell(c['claim'])}  ",
                          f"  证据：{_cell(c['evidence_ids'])}。限制：{_cell(c['limitations'])} "
                          f"缺口：{_cell(c['missing_inputs'])}。", ""])
    lines += ["## 缺口和后续输入", ""]
    for issue in data["issues"]:
        reason = issue["reason"]
        if issue["code"] == "pdos_missing_vectors":
            reason = "本地轨道系数缺失或截断，不能生成 PDOS。原始诊断见 issues.csv。"
        lines.append(f"- {_cell(label(issue.get('source_id')))} · `{_cell(issue['code'])}`："
                     f"{_cell(reason)}")
    for m in data["missing_inputs"]:
        lines.append(f"- `{_cell(m['input_id'])}`：{_cell(m['reason'])}（{_cell(m['path'])}）")
    lines += ["", "以下输入不在本批已核验的证据中，未请求的项目不计入交付失败。"
              "仅有总谱时不能判定 Fano 或相消干涉、整流、局域电流或本征通道数。", ""]
    for k, v in data["capabilities"].items():
        lines.append(f"- `{k}`：尚需{v['required']}。")
    lines += ["", "## 复核入口", "", "按 [来源摘要](evidence.csv) 核对原文件。"
              "[analysis.json](analysis.json) 保留分析参数、原始标识和图表对应关系；"
              "[manifest.json](manifest.json) 记录本包文件摘要。", "",
              " · ".join(f"[{p}]({p})" for p in data["tables"]), ""]
    return "\n".join(lines)
