"""评估层级：这份结果被评估到了哪一层（C10）。

三个层级各自回答一个不同的问题，**不表示"好不好"**：

* ``numerical`` —— 数值不确定度评过没有（有没有 A 类项的数）。
* ``physical``  —— 物理层面有没有可用的闸门真的被评估过（不是"有判据定义"）。
* ``external``  —— 有没有独立的第三方复现（换实现/换人/换机器）。

取值只有 ``assessed`` / ``not_assessed``。刻意不用 ``passed`` / ``failed``：
一个结果的物理层可能"评估过且没通过"，那仍然是 assessed——判据的结论由
``physics_verdict`` 表达，层级只表达"查到了哪一层"。

``not_assessed`` 的每一层都带 ``reason``，因为"没评"和"评了没问题"在报告里
必须长得不一样。
"""

from __future__ import annotations

import json
from pathlib import Path

SCHEMA = "smj.confidence.v1"

LEVELS = ("numerical", "physical", "external")

ASSESSED = "assessed"
NOT_ASSESSED = "not_assessed"

#: 外部复现的落地文件（目前没有任何阶段会产出它——这正是 external 层
#: 一直是 ``not_assessed`` 的原因，也是它存在的意义）。
REPRODUCTION_FILES = ("reproduction.json", "reproduction.json.gz")


def _read_json(path: Path):
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def _level(status: str, reason: str, **extra) -> dict:
    return {"status": status, "reason": reason, **extra}


def numerical_level(run_dir: Path) -> dict:
    """有 A 类预算才算评过。"""
    payload = _read_json(Path(run_dir) / "junction_analyze" / "uncertainty.json")
    if payload is None:
        return _level(NOT_ASSESSED, "没有 uncertainty.json（先跑 smj budget）；"
                                    "不加预算时 u 不是 0，只是没评")
    type_a = payload.get("type_a") or {}
    if type_a.get("u_combined") is None:
        return _level(NOT_ASSESSED, "预算里没有 A 类项有数")
    return _level(ASSESSED, "A 类 u_combined=%s dex" % type_a["u_combined"],
                  u_combined=type_a["u_combined"],
                  assessed_terms=[t.get("name") for t in (type_a.get("terms") or ())
                                  if (t or {}).get("status") == "assessed"])


def physical_level(verdict: dict | None) -> dict:
    """至少一条 physical 类闸门真的被评估过，才算物理层评过。"""
    if not isinstance(verdict, dict):
        return _level(NOT_ASSESSED, "没有判定结果")
    checks = verdict.get("checks") or ()
    applicable = [check for check in checks
                  if isinstance(check, dict) and check.get("physical") is not False
                  and check.get("applicable", True) is not False]
    names = [c.get("name") for c in applicable]
    if not names:
        reason = verdict.get("reason") or "没有可适用的物理闸门"
        return _level(NOT_ASSESSED, reason)
    return _level(ASSESSED, "%d 条物理闸门被评估" % len(names), gates=names)


def external_level(run_dir: Path) -> dict:
    """独立复现的产物存在才算。"""
    run = Path(run_dir)
    for name in REPRODUCTION_FILES:
        payload = _read_json(run / name)
        if isinstance(payload, dict) and payload.get("status") == "assessed":
            return _level(ASSESSED, "有 reproduction.json", source=payload.get("source"))
    return _level(NOT_ASSESSED, "没有独立复现产物（reproduction.json）；"
                                "同一实现重跑只提高数值层的置信度")


def confidence(run_dir, *, verdict: dict | None = None) -> dict:
    """三层各报 status + reason；不合成单一分数。"""
    run = Path(run_dir)
    levels = {
        "numerical": numerical_level(run),
        "physical": physical_level(verdict),
        "external": external_level(run),
    }
    return {"schema": SCHEMA, "levels": levels,
            "assessed": [name for name in LEVELS if levels[name]["status"] == ASSESSED]}


def render_line(payload: dict | None) -> str | None:
    """一行摘要，给 ``smj report`` 用。"""
    if not isinstance(payload, dict) or not isinstance(payload.get("levels"), dict):
        return None
    levels = payload["levels"]
    parts = []
    for name in LEVELS:
        status = (levels.get(name) or {}).get("status") or NOT_ASSESSED
        parts.append(f"{name} {status}")
    return " · ".join(parts)
