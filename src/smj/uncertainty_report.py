"""报告 §0.3 不确定度：A 类合成值与 B 类单边带两栏并列。

从 ``smj.report`` 抽出（2026-12-12，P0-3），让 AIMS 与 TranSIESTA 两条报告
共用同一份格式与口径：A 类可 RSS、B 类单边带、两者永不在文本里合并；预算
缺失时显式写"未做"，不能静默省略（省略会被读成 0）。
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping


def _cell(value: Any) -> str:
    """Markdown 表格单元：压平换行与竖线，避免破坏表结构。"""
    text = "—" if value is None else str(value)
    return text.replace("|", "/").replace("\n", " ").strip()


def _fmt_dex(value: Any) -> str:
    """dex 量级的紧凑格式：不确定度常在 1e-9…1e-1 之间，定宽小数会全变 0。"""
    if value is None:
        return "—"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if number == 0.0:
        return "0"
    return "%.2e" % number


def load_uncertainty(run_dir: str | Path) -> dict[str, Any] | None:
    """把 ``junction_analyze/uncertainty.json`` 收进 manifest（C2，2026-12-09）。

    报告必须把 A 类（可 RSS）与 B 类（单边带）**分两栏**呈现：共模误差做
    平方和会把 25× 的偏差压成 ±5%，所以两者永不在报告里合并（计划 D1/D5）。
    """
    path = Path(run_dir) / "junction_analyze" / "uncertainty.json"
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return {"path": str(path), "error": "uncertainty.json 不可解析: %s" % exc}
    if not isinstance(payload, dict):
        return {"path": str(path), "error": "uncertainty.json 顶层不是对象"}
    type_a = payload.get("type_a") or {}
    type_b = payload.get("type_b") or {}
    if not isinstance(type_a, Mapping) or not isinstance(type_b, Mapping):
        return {"path": str(path), "error": "uncertainty.json 缺 type_a/type_b"}
    return {
        "path": str(path),
        "baseline": payload.get("baseline") or {},
        "type_a": {
            "u_combined": type_a.get("u_combined"),
            "terms": [t for t in (type_a.get("terms") or []) if isinstance(t, Mapping)],
            "rule": type_a.get("rule"),
        },
        "type_b": {
            "terms": [t for t in (type_b.get("terms") or []) if isinstance(t, Mapping)],
            "rule": type_b.get("rule"),
        },
        "protocol": payload.get("protocol") or {},
        "warnings": [w for w in (payload.get("warnings") or []) if w],
    }


def render_uncertainty_section(lines: list[str], unc: Mapping[str, Any]) -> None:
    """§0.3 两栏（C2）：A 类合成值 + B 类单边带，永不合并。"""
    lines.append("## 0.3 不确定度")
    lines.append("")
    if unc.get("error"):
        lines.append("> 预算记录不可用: %s" % _cell(unc.get("error")))
        lines.append("")
        return
    baseline = unc.get("baseline") or {}
    log10 = baseline.get("log10_G_over_G0")
    if log10 is not None:
        lines.append("基线 `log10(G/G0) = %s dex`（G/G0 = %s）。"
                     % (_cell("%.4f" % float(log10)),
                        _cell("%.6g" % float(baseline.get("G_over_G0") or 0.0))))
        lines.append("")
    lines.append("> **两栏不合并**：A 类是数值/统计项（加密、加权平均会缩小）；"
                 "B 类是系统项，在各体系之间共模（同一套泛函/基组/团簇），"
                 "做平方和会把偏差压成看似很小的数（计划 D1/D5）。")
    lines.append("")

    type_a = unc.get("type_a") or {}
    terms_a = type_a.get("terms") or []
    lines.append("### A 类（可 RSS）")
    lines.append("")
    lines.append("| 项 | u (dex) | 方法 | 状态 |")
    lines.append("|---|---:|---|---|")
    assessed: list[tuple[str, float]] = []
    missing_a: list[str] = []
    for term in terms_a:
        name = str(term.get("name") or "?")
        status = term.get("status")
        if status == "assessed":
            u = term.get("u")
            try:
                assessed.append((name, abs(float(u))))
            except (TypeError, ValueError):
                assessed.append((name, 0.0))
            lines.append("| `%s` | %s | %s | assessed |"
                         % (_cell(name), _fmt_dex(u), _cell(term.get("method"))))
        else:
            missing_a.append(name)
            lines.append("| `%s` | — | — | not_assessed |" % _cell(name))
    combined = type_a.get("u_combined")
    lines.append("| **合成 u_A** | **%s** | sqrt(Σ u_i²) | — |"
                 % _fmt_dex(combined))
    lines.append("")
    if assessed:
        name, value = max(assessed, key=lambda item: item[1])
        share = ""
        try:
            total = float(combined)
        except (TypeError, ValueError):
            total = 0.0
        if total > 0:
            share = "（占 u_A 的 %.0f%%）" % (100.0 * (value * value) / (total * total))
        lines.append("- 主导项：`%s`，u = %s dex%s。" % (name, _fmt_dex(value), share))
    if missing_a:
        lines.append("- `not_assessed`（**不是 0**，只是这项没有数据）：%s。"
                     % ", ".join("`%s`" % n for n in missing_a))
        lines.append("- 缺项意味着 u_A 是**下限**：本 run 的 A 类不确定度至少这么大。")
    lines.append("")

    type_b = unc.get("type_b") or {}
    terms_b = type_b.get("terms") or []
    lines.append("### B 类（单边带，只并列）")
    lines.append("")
    lines.append("| 项 | 单边带 (dex) | 状态 | 说明 |")
    lines.append("|---|---|---|---|")
    for term in terms_b:
        name = str(term.get("name") or "?")
        status = term.get("status")
        band = term.get("band") or {}
        if status == "assessed" and band:
            band_text = "[%s, %s]" % (_fmt_dex(band.get("low")),
                                      _fmt_dex(band.get("high")))
            note = term.get("note") or term.get("method")
        else:
            band_text = "—"
            note = term.get("reason")
        lines.append("| `%s` | %s | %s | %s |"
                     % (_cell(name), _cell(band_text), _cell(status), _cell(note)))
    lines.append("")

    protocol = unc.get("protocol") or {}
    if protocol and not protocol.get("consistent", True):
        lines.append("> **协议不一致**：基线 `%s…` 与变体 `%s…` 的 `protocol_sha256` 不同，"
                     "B 类单边带因此是「协议差 + 该因素差」的上界，不是纯粹的因素效应（D2）。"
                     % (_cell(str(protocol.get("baseline") or "")[:8]),
                        _cell(",".join(
                            str(v.get("protocol_sha256") or "")[:8]
                            for v in (protocol.get("variants") or [])
                            if isinstance(v, Mapping)) or "?")))
        lines.append("")
    for warning in unc.get("warnings") or []:
        lines.append("- %s" % _cell(warning))
    if unc.get("warnings"):
        lines.append("")
