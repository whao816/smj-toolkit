"""Reports for the six-stage SIESTA route, using collected evidence only."""
from __future__ import annotations

from pathlib import Path

from ..errors import StageError
from ..state import RunLayout, now_iso
from ..uncertainty_report import load_uncertainty, render_uncertainty_section
from . import get_stage
from .checks import LABELS, collect
from .io import read_json
from .workflow import check_outputs, stage_protocol


def _kconv(run_dir):
    path = Path(run_dir) / "kconv.json"
    if not path.is_file():
        return None
    from .kconv import verified
    return verified(path, run_dir)


def _physics_verdict(scf, kconv):
    """Legacy two-axis reduction only; never use it to assign a physical verdict."""
    screening = (scf or {}).get("screening")
    if not isinstance(screening, dict):
        screening = {}
    if screening.get("status") == "failed" or (kconv and kconv.get("passed") is False):
        return "failed"
    if screening.get("status") == "passed" and kconv and kconv.get("passed") is True:
        return "passed"
    return "inconclusive"


def _verdict_reason(scf, kconv):
    screening = (scf or {}).get("screening")
    status = screening.get("status") if isinstance(screening, dict) else None
    if status == "failed":
        return "屏蔽判据未通过"
    if kconv and kconv.get("passed") is False:
        return "横向 k 点相对变化超过容差"
    if status != "passed":
        return "屏蔽证据缺失"
    return "横向 k 点收敛证据尚未生成"


def evidence(run_dir, state, config=None, *, checks=None):
    layout = RunLayout(run_dir)
    issues = {}
    detail = {}
    contacts = scf = result = dscf = None
    for name in state.order:
        stage, record = get_stage(name), state.stage(name)
        detail[name] = {"status": record.status, "job_id": record.job_id, "error": record.error,
                        "outputs_sha256": record.outputs_sha256, "protocol_sha256": record.extra.get("siesta_protocol")}
        try:
            if record.status != "collected":
                raise StageError(f"状态为 {record.status}" + (f"，{record.error}" if record.error else ""))
            recorded_parents = record.extra.get("siesta_parents") or {}
            failed_parents = [p for p in recorded_parents if p in issues]
            if failed_parents:
                raise StageError("上游待核实 " + ", ".join(failed_parents))
            if recorded_parents != {p: state.stage(p).outputs_sha256 for p in recorded_parents}:
                raise StageError("上游产物摘要已变化")
            protocol = record.extra.get("siesta_protocol")
            if not protocol or (config and protocol != stage_protocol(config, name)):
                raise StageError("运行协议与本阶段记录不符")
            paths = {Path(file).name: layout.artifact(name, file) for file in record.outputs_sha256}
            if not set(stage.outputs).issubset(paths):
                raise StageError("标准产物缺少采集摘要")
            check_outputs(layout, name, record)
            if name == "molecule_dscf":
                dscf = read_json(paths["dscf.json"])
                if dscf.get("schema") != "smj.siesta-dscf.v2":
                    raise StageError("ΔSCF 结果 schema 不受支持（需要 smj.siesta-dscf.v2）")
            elif name == "siesta_junction_relax":
                contacts = read_json(paths["contacts.json"])
                if contacts.get("passed") is not True:
                    raise StageError("最终接触或电极匹配未通过")
            elif name == "transiesta_scf":
                saved = read_json(paths["scf.json"])
                if saved.get("open_boundary_converged") is not True:
                    raise StageError("缺少开放边界自洽收敛记录")
                scf = saved
            elif name == "junction_analyze":
                saved = read_json(paths["results.json"])
                if saved.get("backend") != "transiesta" or saved.get("contacts") != contacts:
                    raise StageError("输运结果与本次结构或路线不符")
                result = saved
        except (StageError, OSError, ValueError) as exc:
            issues[name] = str(exc)
    rows, kconv = collect(run_dir, scf, result, checks)
    for row in rows:
        if row["axis"] in ("screening", "thermal_window", "fermi_quadrature"):
            name, file = (("transiesta_scf", "scf.json") if row["axis"] == "screening"
                          else ("junction_analyze", "results.json"))
            row["file"] = str(layout.artifact(name, file))
            hashes = detail.get(name, {}).get("outputs_sha256") or {}
            row["evidence_sha256"] = next((d for k, d in hashes.items() if Path(k).name == file), None)
            row["temperature_K"] = (result or {}).get("temperature_K")
            source = "transiesta_scf" if row["axis"] == "screening" else "tbtrans_te"
            row["sources"] = {"current": {"run_dir": str(Path(run_dir).resolve()),
                                          "job_id": detail.get(source, {}).get("job_id")}}
    original = (result or {}).get("physical_verdict")
    # A numerical agreement is not a physical verdict. Missing historical
    # verdicts stay explicitly missing, with a conservative display fallback.
    verdict = original if original in ("passed", "failed", "inconclusive") else "inconclusive"
    return {"stages": detail, "issues": issues, "contacts": contacts, "scf": scf,
            "transport": result, "dscf": dscf, "kconv": kconv,
            "checks": rows, "original_verdict": original, "physics_verdict": verdict}


def manifest(run_dir, state, config, rid, spec, run_spec, provenance, include_checks, warnings,
             *, checks=None):
    audit = evidence(run_dir, state, config, checks=checks)
    issues = audit["issues"]
    verdict = {"engineering_passed": not issues, "physics_verdict": audit["physics_verdict"],
               "errors": len(issues), "warnings": len((audit["transport"] or {}).get("warnings", []))}
    return {"schema": "smj.report.v1", "backend": "transiesta", "run_id": rid,
            "root": str(run_dir), "generated_at": now_iso(), "run_spec": run_spec, "spec": spec,
            "provenance": provenance, "state": {"stages": state.statuses(), "is_done": not issues,
                                                "first_incomplete": next(iter(issues), None)},
            "stages": audit["stages"], "stage_issues": issues, "contacts": audit["contacts"],
            "scf": audit["scf"], "transport": audit["transport"], "dscf": audit["dscf"],
            "checks": audit["checks"], "original_verdict": audit["original_verdict"],
            "kconv": audit["kconv"], "uncertainty": load_uncertainty(run_dir),
            "warnings": warnings, "verdict": verdict if include_checks else None}


def _screening_text(screening):
    if not isinstance(screening, dict):
        return str(screening or "unverified")
    parts = [f"状态 {screening.get('status', 'unverified')}"]
    for side, values in (screening.get("sides") or {}).items():
        outer = values.get("outermost_delta_e")
        second = values.get("second_outermost_delta_e")
        if outer is not None and second is not None:
            parts.append(f"{side} 最外两层 Δq={outer:+.2e}/{second:+.2e} e")
    spread = screening.get("electrode_layer_spread_e")
    if spread is not None:
        parts.append(f"电极层间 spread={spread:.2e} e")
    if screening.get("reason"):
        parts.append(f"原因：{screening['reason']}")
    if screening.get("criterion"):
        parts.append(f"判据：{screening['criterion']}")
    return "；".join(parts)


def _render_checks(lines, data):
    lines.extend(["", "## 分项数值检查", "",
                  "电导检查仅适用于所列温度的 G/G₀，不推及 S 或 Kₑ。未评估不等于通过。",
                  "", "| 检查 | 状态 | 观测与判据 |", "|---|---|---|"])
    for row in data["checks"]:
        axis, value = row["axis"], row["observed"]
        detail = row.get("reason") or "—"
        if axis == "screening" and value is not None and row["tolerance"] is not None:
            detail = (f"最外两层最大绝对偏差 {value['max_abs_outer_delta_e']:.4g} e，"
                      f"容差 {row['tolerance']:.4g} e")
        elif axis == "thermal_window" and value is not None:
            detail = f"覆盖率 {value:.6g}，下限 {row['tolerance']['minimum']:.4g}"
        elif axis == "fermi_quadrature" and value is not None:
            limit = row["tolerance"]
            detail = (f"权重比 {value['ratio']:.6g}（1 ± {limit['abs_ratio_minus_one']:.3g}），"
                      f"一阶矩 {value['first_moment_kbt']:.3g} kBT"
                      f"（绝对值 ≤ {limit['abs_first_moment_kbt']:.3g} kBT）")
        elif "grids" in row and row["status"] != "invalid":
            names = " → ".join(Path(s["run_dir"]).name for s in row["sources"].values())
            change = "参考电导为零" if value is None else f"ΔG/G = {100 * value:+.4f}%"
            label = (" → ".join(map(str, row["layers"])) + " 层" if "layers" in row
                     else ", ".join(row["meshes"]))
            detail = (f"{names}（{label}），{row['temperature_K']:g} K，"
                      f"{change}，容差 {100 * row['tolerance']:g}%")
        detail = detail.replace("|", "\\|").replace("\n", " ")
        lines.append(f"| {LABELS[axis]} | **{row['status']}** | {detail} |")
    if any(r["axis"] == "thickness" and r["status"] == "failed" for r in data["checks"]):
        lines.extend(["", "> **不能声称厚度收敛**：这对固定接触器件未通过厚度检查。"
                      "其他轴的通过不能抵消此项；不据此判定其他厚度或材料机制。"])
    if data.get("verdict"):
        original = data.get("original_verdict") or "未记录（按 inconclusive 展示）"
        lines.extend(["", f"原始物理判定：**{original}**。上述检查不会改写历史判定。"])


def render(data):
    lines = [f"# {data['run_id']} 零偏压电子输运报告", "",
             "计算路线为 SIESTA → TranSIESTA → TBtrans。", ""]
    uncertainty = data.get("uncertainty")
    if isinstance(uncertainty, dict):
        render_uncertainty_section(lines, uncertainty)
    elif "uncertainty" in data:
        lines.extend(["## 0.3 不确定度", "",
                      "> 未做预算：run 目录下没有 `junction_analyze/uncertainty.json`。"
                      "先跑 `smj budget <run>`；在此之前 A/B 两栏都是空的，"
                      "不等于「不确定度为 0」。", ""])
    lines.extend(["## 阶段与采集证据", "", "| 阶段 | 状态 | 作业号 | 复核 |", "|---|---|---|---|"])
    for name, entry in data["stages"].items():
        issue = data["stage_issues"].get(name, "已核对")
        lines.append(f"| {name} | {entry['status']} | {entry['job_id'] or '—'} | {issue} |")
    contacts = data["contacts"] or {}
    change = contacts.get("fixed_geometry")
    if change:
        lines.extend(["", "## 固定接触几何的电极厚度测试", "",
                      f"每侧 Au 由 {change['source_layers']} 层改为 {change['target_layers']} 层。"
                      "仅调整远端电极层，当前厚度未重新弛豫。",
                      f"保留原子的最大坐标还原误差为 {change['max_coordinate_error_A']:.3g} Å。",
                      f"来源几何 SHA-256 为 `{change['source_geometry_sha256']}`。"])
    if contacts.get("contacts"):
        lines.extend(["", "## 最终接触结构", "",
                      "| 电极 | 形貌 | 初始位点 | 最终位点 | 锚点编号 | 配位数 |",
                      "|---|---|---|---|---|---|"])
        for side, contact in contacts["contacts"].items():
            values = [contact.get(k, "—") for k in ("motif", "initial_site", "final_site",
                                                     "anchor_id", "coordination")]
            lines.append("| " + " | ".join(map(str, [side, *values])) + " |")
    dscf = data.get("dscf")
    if dscf:
        lines.extend(["", "## ΔSCF 电离势 / 电子亲和（气相垂直）", "",
                      "单点计算，几何取 `molecule_opt/opt.xyz`；这是气相垂直量，"
                      "不是器件里的充电能。SIESTA 对带电立方胞自动加 Makov–Payne "
                      "领头项（`Emadel`），下表 IP/EA 用的是已含该修正的总能。", "",
                      "| 量 | eV |", "|---|---:|"])
        for key, label in (("ip_eV", "IP"), ("ea_eV", "EA"), ("u_eV", "U = IP − EA")):
            value = dscf.get(key)
            lines.append(f"| {label} | {'—' if value is None else f'{value:.6f}'} |")
        lines.extend(["", "| 态 | 电荷 | 多重度 | 总能 (eV) | Emadel (eV) | SCF 迭代 |",
                      "|---|---:|---:|---:|---:|---:|"])
        for name in ("neutral", "cation", "anion"):
            state = (dscf.get("states") or {}).get(name) or {}
            energy = state.get("energy_eV")
            emadel = state.get("madelung_eV")
            lines.append(f"| {name} | {state.get('charge', '—')} | {state.get('multiplicity', '—')} | "
                         f"{'—' if energy is None else f'{energy:.6f}'} | "
                         f"{'—' if emadel is None else f'{emadel:.6f}'} | "
                         f"{state.get('scf_iterations', '—')} |")
        uncorrected = (dscf.get("ip_uncorrected_eV"), dscf.get("ea_uncorrected_eV"),
                       dscf.get("u_uncorrected_eV"))
        if any(value is not None for value in uncorrected):
            def _fmt(value):
                return "—" if value is None else "%.6f" % value
            lines.append("")
            lines.append("未修正口径（总能减去 SIESTA 已加的 Emadel，仅作诊断）："
                         "IP=%s、EA=%s、U=%s eV。"
                         % tuple(_fmt(value) for value in uncorrected))
        for warning in dscf.get("warnings") or []:
            lines.extend(["", f"> 注意：{warning}"])
    scf = data.get("scf")
    if scf:
        lines.extend(["", f"开放边界 SCF 电荷偏差为 {scf.get('charge_deviation_e', '—')} e。"
                      f"电极边界屏蔽证据为 {_screening_text(scf.get('screening'))}。"])
    lines.extend(["", "## 线性电导", ""])
    result = data["transport"]
    if result:
        lines.extend(["| 量 | 值 |", "|---|---|",
                      f"| G/G₀ | {result['G_over_G0']:.10g} |",
                      f"| G (S) | {result['G_S']:.10g} |",
                      f"| 分析温度 (K) | {result['temperature_K']} |",
                      f"| 占据展宽 (eV) | {result['smearing_eV']} |",
                      f"| 共同费米能级 (eV) | {result['fermi_eV']} |",
                      f"| 自旋约定 | {result['spin_convention']} |",
                      ""])
        entry = data["stages"]["junction_analyze"]
        image = next((Path("junction_analyze") / p for p in entry["outputs_sha256"]
                      if Path(p).name == "T_E.png"), None)
        if image:
            lines.append(f"![相对费米能级的透射谱](<{image.as_posix()}>)")
        lines.extend(f"\n积分提示：{warning}" for warning in result.get("warnings", []))
    else:
        lines.append("本次计算缺少完整、可核实的阶段记录。")
    kconv = data.get("kconv")
    if kconv and not data.get("checks"):
        left, right = kconv["base"], kconv["refined"]
        metric = kconv["metrics"]["G_over_G0"]
        relative = metric.get("relative_change")
        relative_text = "n/a" if relative is None else f"{100.0 * relative:+.3f}%"
        meshes = ", ".join(kconv.get("refined_meshes", []))
        lines.extend(["", "## 横向 k 点收敛", "", f"加密网格 {meshes}", "",
                      "| 网格 | G/G₀ | E_F (eV) |", "|---|---:|---:|",
                      f"| {left.get('name', left['run'])} | {left['G_over_G0']:.10g} | {left['fermi_eV']:.9f} |",
                      f"| {right.get('name', right['run'])} | {right['G_over_G0']:.10g} | {right['fermi_eV']:.9f} |",
                      "",
                      f"相对变化 {relative_text}，容差 {100.0 * kconv['tolerance']:.2f}%；"
                      f"判定 **{'passed' if kconv['passed'] else 'failed'}**。"])
    if data.get("checks"):
        _render_checks(lines, data)
    elif data.get("verdict"):
        verdict = data["verdict"]["physics_verdict"]
        if verdict == "passed":
            lines.extend(["", "数值判据（横向 k 点与屏蔽）通过；这不构成实验有效性证据。"])
        elif verdict == "failed":
            reason = _verdict_reason(data.get("scf"), data.get("kconv"))
            lines.extend(["", f"物理判定为 **failed**：{reason}。"])
        else:
            reason = _verdict_reason(data.get("scf"), data.get("kconv"))
            lines.extend(["", f"物理判定为 **inconclusive**：{reason}。"])
    lines.extend(["", "## 产物与来源", ""])
    for stage, entry in data["stages"].items():
        for file in entry["outputs_sha256"]:
            path = (Path(stage) / file).as_posix()
            lines.append(f"- [{path}](<{path}>)")
    return "\n".join(lines) + "\n"
