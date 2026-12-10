"""蜕变关系登记表（C7, 2026-12-09）。

为什么需要它
------------
判据表（``junction/criteria.py``）回答"这次算出来的数满足条件吗"，
回答不了"我改了一个**不该影响结果**的旋钮，结果动了没有"。后者是另一类
证据：它证明方法在参数空间上是可控的，而不是碰巧满足了几条线。

蜕变测试（metamorphic testing）的标准做法是：不要求知道正确答案，只要求
知道输入变了以后输出**必须怎么变**。这里登记三种关系：

``invariance``
    不该影响的旋钮，输出必须不变（容差内）。
``bounded_change``
    必须有影响、幅度已知的旋钮：相对变化必须落在已测区间，且相邻两步必须
    衰减——收敛序列的**形状**本身就是判据。
``known_violation``
    已知不成立的关系。登记为 frozen，ratchet 只减不增；哪天它开始通过，
    报 ``unexpectedly_passed``。那是"该更新登记表"的信号，不是可以悄悄变绿
    的消息。

与 ``AGENTS.md`` 的关系：本模块**只读已有产物**（``kconv.json``、
``results.json``、``TE.dat``），不提交任何计算。缺数据的关系一律
``not_assessed``，绝不静默跳过——跳过会被读成"已验证"。

关系与数据分开
--------------
"改什么、必须怎样"写在 :data:`RELATIONS` 里；"哪两个 run"写在
``metamorphic/dataset.yaml``。这样 CI 能用合成夹具测关系本身，真实 run 只在
本地/夜间评估。
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping

import yaml

from .errors import SmjError
from .uncertainty import log10_conductance

SCHEMA = "smj.metamorphic.v1"
DEFAULT_DATASET = Path("metamorphic") / "dataset.yaml"

#: 评测结果。``passed``/``violated`` 是常规两态；``known_violation`` 表示
#: "按登记应当失败，且确实失败了"；``unexpectedly_passed`` 表示冻结的关系
#: 开始通过（需要人来更新登记表）；``not_assessed`` 表示数据集没喂数据。
OUTCOMES = ("passed", "violated", "known_violation", "unexpectedly_passed",
            "not_assessed")

#: 已知不成立的关系。只减不增（同 ``criteria.KNOWN_GAPS`` 的 ratchet 做法）。
KNOWN_VIOLATIONS: frozenset[str] = frozenset({"cluster_size_invariance"})

RELATIONS: tuple[dict[str, Any], ...] = (
    {
        "id": "tip_direction_invariance",
        "kind": "invariance",
        "claim": "硫醇盐 BDT 上 tip_direction: axis → lone_pair 不改变 G"
                 "（若变，说明接触没生效）",
        "tolerance_relative": 0.02,
        "evidence": "计划 §T3 首批关系 1；接触几何正确时尖端朝向只改变局域"
                    "轨道形状，不改变耦合积分",
    },
    {
        "id": "k_mesh_steps_decay",
        "kind": "bounded_change",
        "claim": "k 网格加密时 G 的相对变化必须逐步衰减（已测 +22.9% → +5.7%）",
        "min_step_relative": 0.01,
        "evidence": "计划 §T3 首批关系 2；bpy-k5（+22.85%）→ bpy-k5-tb7"
                    "（+5.65%）",
    },
    {
        "id": "cluster_size_invariance",
        "kind": "known_violation",
        "claim": "团簇 37 → 60 Au 收敛后 G 必须不变",
        "tolerance_relative": 0.05,
        "evidence": "1/spin 假峰把 T(E_F) 抬到 0.32/0.36，翻转 E/Z 次序——"
                    "这条不成立是**发现**：簇尺寸不是数值轴而是物理轴（风险 R2）",
    },
)


def relations() -> tuple[dict[str, Any], ...]:
    """关系登记表（只读副本，避免调用方改动模块级常量）。"""
    return tuple(dict(item) for item in RELATIONS)


def load_dataset(path: str | Path) -> dict[str, Any]:
    """读 ``metamorphic/dataset.yaml`` → ``{关系 id: 输入}``。"""
    p = Path(path)
    try:
        payload = yaml.safe_load(p.read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise SmjError("找不到蜕变关系数据集: %s" % p) from None
    if payload is None:
        payload = {}
    if not isinstance(payload, Mapping):
        raise SmjError("数据集顶层必须是映射: %s" % p)
    entries = payload.get("relations")
    if not isinstance(entries, Mapping):
        raise SmjError("数据集缺少 relations 映射: %s" % p)
    return dict(entries)


def _outcome(spec: Mapping[str, Any], status: str, detail: str,
             evidence: Mapping[str, Any] | None = None) -> dict[str, Any]:
    return {
        "id": spec["id"],
        "kind": spec["kind"],
        "claim": spec["claim"],
        "status": status,
        "detail": detail,
        "evidence": dict(evidence or {}),
        "frozen": spec["kind"] == "known_violation",
    }


def _rel_from_log10(a: float, b: float) -> float:
    """两个 ``log10`` 值 → 相对变化 ``(G_b - G_a) / G_a``。"""
    return 10.0 ** (b - a) - 1.0


def _eval_invariance(spec: Mapping[str, Any], entry: Mapping[str, Any],
                     base: Path, temperature: float) -> dict[str, Any]:
    first = entry.get("a")
    second = entry.get("b")
    if not (first and second):
        raise SmjError("缺少 a/b 两个 run 目录")
    try:
        log_a = log10_conductance(base / str(first), temperature=temperature)
        log_b = log10_conductance(base / str(second), temperature=temperature)
    except (FileNotFoundError, SmjError) as exc:
        raise SmjError("读不到透射谱: %s" % exc) from None
    rel = _rel_from_log10(log_a, log_b)
    tol = float(spec["tolerance_relative"])
    passed = abs(rel) <= tol
    detail = ("G/G0 = %.4g → %.4g，相对变化 %+.2f%%（容差 ±%.1f%%）"
              % (10.0 ** log_a, 10.0 ** log_b, 100.0 * rel, 100.0 * tol))
    evidence = {"log10_a": log_a, "log10_b": log_b, "relative_change": rel,
                "tolerance_relative": tol}
    if spec["kind"] == "known_violation":
        status = "unexpectedly_passed" if passed else "known_violation"
        if passed:
            detail += "；已登记为 known_violation 却通过——该更新登记表"
        return _outcome(spec, status, detail, evidence)
    return _outcome(spec, "passed" if passed else "violated", detail, evidence)


def _eval_chain(spec: Mapping[str, Any], entry: Mapping[str, Any],
                base: Path) -> dict[str, Any]:
    """一串首尾相接的 ``kconv.json``：步长必须可辨且逐级衰减。"""
    chain = entry.get("chain")
    if not isinstance(chain, list) or len(chain) < 2:
        raise SmjError("chain 至少需要两个 kconv.json（先粗后细）")

    steps: list[float] = []
    previous_refined: str | None = None
    for raw in chain:
        path = base / str(raw)
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except FileNotFoundError:
            raise SmjError("找不到 %s" % path) from None
        except json.JSONDecodeError as exc:
            raise SmjError("%s 不是合法 JSON: %s" % (path, exc)) from None
        base_name = (payload.get("base") or {}).get("name")
        if previous_refined is not None and base_name != previous_refined:
            raise SmjError(
                "链不连续：%s 的 base=%r，上一段的 refined=%r"
                % (path.name, base_name, previous_refined))
        previous_refined = (payload.get("refined") or {}).get("name")
        value = ((payload.get("metrics") or {}).get("G_over_G0") or {}).get(
            "relative_change")
        if not isinstance(value, (int, float)):
            raise SmjError("%s 缺 metrics.G_over_G0.relative_change" % path.name)
        steps.append(float(value))

    min_step = float(spec["min_step_relative"])
    meaningful = all(abs(step) >= min_step for step in steps)
    decaying = all(abs(steps[i + 1]) < abs(steps[i]) for i in range(len(steps) - 1))
    passed = meaningful and decaying
    shown = " → ".join("%+.2f%%" % (100.0 * step) for step in steps)
    detail = "各段相对变化 %s" % shown
    if not meaningful:
        detail += "；有段小于 %.1f%%（k 网格没真正改变结果）" % (100.0 * min_step)
    elif not decaying:
        detail += "；步长未衰减（不是收敛序列）"
    return _outcome(spec, "passed" if passed else "violated", detail,
                    {"steps": steps, "min_step_relative": min_step,
                     "decaying": decaying, "meaningful": meaningful})


def evaluate(dataset: Mapping[str, Any], *, root: str | Path | None = None,
             temperature: float = 300.0) -> dict[str, Any]:
    """对每条登记关系求值。

    ``dataset`` 是 :func:`load_dataset` 的返回值；``root`` 是数据集里相对路径
    的基准目录（默认当前工作目录，即仓库根）。
    """
    base = Path(root) if root is not None else Path.cwd()
    items: list[dict[str, Any]] = []
    for spec in RELATIONS:
        entry = dataset.get(spec["id"])
        if not isinstance(entry, Mapping):
            items.append(_outcome(
                spec, "not_assessed",
                "数据集未提供该关系（见 %s）" % DEFAULT_DATASET.as_posix()))
            continue
        try:
            if spec["kind"] == "bounded_change":
                items.append(_eval_chain(spec, entry, base))
            else:
                items.append(_eval_invariance(spec, entry, base, temperature))
        except SmjError as exc:
            items.append(_outcome(spec, "not_assessed", str(exc)))

    counts = {status: 0 for status in OUTCOMES}
    for item in items:
        counts[item["status"]] += 1
    return {
        "schema": SCHEMA,
        "root": str(base),
        "relations": items,
        "summary": counts,
        "ok": not counts["violated"] and not counts["unexpectedly_passed"],
        "frozen": sorted(KNOWN_VIOLATIONS),
    }


def render(payload: Mapping[str, Any]) -> str:
    """人读表格（``smj verify --metamorphic`` 与报告共用）。"""
    lines = ["蜕变关系（%s）" % payload.get("schema", SCHEMA)]
    lines.append("| 关系 | 类型 | 结果 | 说明 |")
    lines.append("|---|---|---|---|")
    for item in payload.get("relations") or []:
        lines.append("| `%s` | %s | **%s** | %s |"
                     % (item["id"], item["kind"], item["status"], item["detail"]))
    summary = payload.get("summary") or {}
    parts = ["%s=%d" % (key, value) for key, value in summary.items() if value]
    lines.append("")
    lines.append("合计: %s" % (", ".join(parts) if parts else "无"))
    return "\n".join(lines)

