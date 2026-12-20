"""不确定度预算：Richardson/GCI、两档矩形、协议闸门、A/B 两栏。

C1（2026-12-09）。设计口径见 ``docs/credibility-devplan-2026-12-09.md``
§1 T1 与附录 A：

* **A 类（可 RSS）**——数值轴上可独立取值的离散化误差：k 点、积分网格、
  能量窗、E_F 对齐。彼此独立，合成 ``u_A = sqrt(Σ u_i²)``。
* **B 类（单边带）**——方法/体系方向的系统误差：基组档、团簇尺寸、泛函、
  锚定化学。共模、方向未知，逐项给单边带，**不与 A 类合并**；
  共模误差做 RSS 会把 25× 的偏差压成 ±5%。
* **缺数据的轴写 ``status: not_assessed``**，不写 0——0 会被读成
  "这项没问题"，而实际含义是"这项没测"。

三条硬规则：

1. 两栏之间不许任何算术合并（``combine_type_a`` 只吃 A 类）；
2. 走 GCI 的轴必须先过加密比校验（``RATIO_TOLERANCE``），
   r 不恒定就降级 ``two_level_rect`` 并在输出里写明原因（D6）；
3. 跨 ``protocol_sha256`` 的变体只并列、不合成（C3 / D2）——
   light 与 tight 的差别是 method variation，不是 repeatability。
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .analysis import shifted_moments, transport_rows
from .errors import SmjError
from .junction.landauer import KB_EV_PER_K, fermi_quadrature

SCHEMA = "smj.uncertainty.v1"

#: 加密比"恒定"的判据。D6：r 不恒定时 Richardson 的观测阶不可信，
#: 改用两档矩形；两者差约 3 倍（5.6% vs 16.7%），必须让读者看出用的哪个。
RATIO_TOLERANCE = 1e-9
#: 三档相邻相对差低于此值即视为在双精度噪声底，观测阶无意义。
NOISE_FLOOR = 1e-6
#: 观测阶的可信上限。平滑谱的 trapz/截断误差远不会给出 p≈10，
#: 超过这个数说明三档差都在噪声里，相除把噪声放大成了"阶"。
MAX_TRUSTED_ORDER = 6.0
#: Roache 建议的安全系数：三档 1.25；两档只能用 3.0。
SAFETY_FACTOR_THREE = 1.25
SAFETY_FACTOR_TWO = 3.0
#: E_F 对齐误差的默认输入（eV）。C0 实测 ±10 meV 已让 ΔS≈|S|。
DEFAULT_ALIGNMENT_UNCERTAINTY_EV = 0.01
#: 能量窗扫描的几何加密比（0.25→0.5→1.0 倍半宽）。
WINDOW_FRACTIONS = (0.25, 0.5, 1.0)
WINDOW_RATIO = 2.0
#: 积分网格抽稀的步长（加密比恒为 2）。
GRID_STRIDES = (4, 2, 1)
#: 预算默认作用在哪个指标上（G/G0 的对数，加性、对称）。
METRIC = "log10_G_over_G0_like"


class ProtocolMismatch(SmjError):
    """跨 ``protocol_sha256`` 的合成被拒绝（C3）。"""


# --------------------------------------------------------------------------- #
# 纯函数：三档 Richardson / GCI、两档矩形、合成
# --------------------------------------------------------------------------- #
def two_level_rect(a: float, b: float) -> dict[str, Any]:
    """两档差 → 标准不确定度（矩形分布，半宽 |Δ|/2，``u = a/√3``）。"""
    first = float(a)
    second = float(b)
    delta = second - first
    return {
        "method": "two_level_rect",
        "derived_order": None,  # 两档差法没有观测阶
        "pair": [first, second],
        "delta": delta,
        "u": abs(delta) / (2.0 * math.sqrt(3.0)),
        "note": "只知道真值落在两档之间；对称矩形分布，不能当单调收敛外推",
    }


def richardson(
    values: Sequence[float],
    ratios: Sequence[float] | None = None,
    *,
    safety: float | None = None,
) -> dict[str, Any]:
    """三档加密序列 → 观测阶 p、外推值、GCI。

    ``values`` 按**由粗到细**排列。``ratios`` 是相邻两档的加密比
    ``(r12, r23)``，缺省 ``(2, 2)``。

    加密比不恒定、相邻两档相同、或观测阶 ``p <= 0``（序列不单调收敛）时
    **不报 GCI**，降级为 :func:`two_level_rect` 并写明 ``reason``——这是 D6
    的要求：宁可给一个保守的区间，也不给一个形式上有 p 但其实无意义的数。
    """
    vals = [float(item) for item in values]
    if len(vals) != 3:
        raise ValueError("Richardson 需要三档数据，收到 %d 档" % len(vals))
    if ratios is None:
        pair = (2.0, 2.0)
    else:
        pair = tuple(float(item) for item in ratios)
        if len(pair) != 2:
            raise ValueError("ratios 需要两个加密比 (r12, r23)")
    if not all(math.isfinite(item) for item in vals):
        raise ValueError("Richardson 的输入必须是有限数（含 -inf 的档先做守卫）")
    if not all(math.isfinite(item) and item > 1.0 for item in pair):
        raise ValueError("加密比必须是 > 1 的有限数")

    r1, r2 = pair
    if abs(r1 - r2) > RATIO_TOLERANCE:
        fallback = two_level_rect(vals[1], vals[2])
        fallback["ratios"] = [r1, r2]
        fallback["reason"] = (
            "加密比不恒定（%.6g vs %.6g），GCI 不可用" % (r1, r2))
        return fallback

    r = r1
    coarse = vals[1] - vals[0]
    fine = vals[2] - vals[1]
    if coarse == 0.0 or fine == 0.0:
        fallback = two_level_rect(vals[1], vals[2])
        fallback["ratios"] = [r, r]
        fallback["reason"] = "相邻两档数值相同，观测阶不可求"
        return fallback
    if coarse * fine < 0.0:
        fallback = two_level_rect(vals[1], vals[2])
        fallback["ratios"] = [r, r]
        fallback["reason"] = "序列不单调收敛（相邻差变号），GCI 的前提不成立"
        return fallback

    fine_relative = abs(fine) / abs(vals[2]) if vals[2] else math.inf
    if fine_relative < NOISE_FLOOR:
        # 三档差异已在双精度噪声底附近：此时观测阶是除出来的噪声
        # （实测会给出 p≈10），GCI 也随之变得任意小。只用相邻差作上界。
        return {
            "method": "below_resolution",
            "values": vals,
            "ratios": [r, r],
            "derived_order": None,  # 未给出观测阶：三档全在噪声里
            "adjacent_relative_change": fine_relative,
            "gci": None,
            "u": fine_relative,
            "note": "相邻两档相对差 %.2e 低于 %.0e（双精度噪声底），"
                    "观测阶无意义；把该差本身当作误差上界"
                    % (fine_relative, NOISE_FLOOR),
        }

    # 由粗到细：v0 粗、v2 细；粗差/细差 = r^p。
    order = math.log(abs(coarse / fine)) / math.log(r)
    if not math.isfinite(order) or order <= 0.0:
        fallback = two_level_rect(vals[1], vals[2])
        fallback["ratios"] = [r, r]
        fallback["reason"] = "观测阶 p=%.3f ≤ 0（序列不单调收敛）" % order
        return fallback
    if order > MAX_TRUSTED_ORDER:
        # 平滑谱的离散化误差不会给出 p≈10：那是三档差都落在噪声里、
        # 相除放大出来的"阶"。此时 GCI 会小到任意，改用相邻差作上界。
        return {
            "method": "noise_limited",
            "values": vals,
            "ratios": [r, r],
            "derived_order": order,
            "adjacent_relative_change": fine_relative,
            "gci": None,
            "u": fine_relative,
            "note": "观测阶 p=%.1f 高于可信上限 %.0f，判为噪声主导；"
                    "用相邻两档相对差作误差上界" % (order, MAX_TRUSTED_ORDER),
        }

    factor = r ** order - 1.0
    extrapolated = vals[2] + (vals[2] - vals[1]) / factor
    adjacent = abs(vals[2] - vals[1]) / abs(vals[2]) if vals[2] else math.inf
    fs = SAFETY_FACTOR_THREE if safety is None else float(safety)
    bound = fs * adjacent / factor
    return {
        "method": "richardson",
        "values": vals,
        "ratios": [r, r],
        "derived_order": order,
        "extrapolated": extrapolated,
        "adjacent_relative_change": adjacent,
        "safety_factor": fs,
        "gci": bound,
        "u": bound,
        "note": "散布看 adjacent_relative_change，不确定度看 u（GCI）；两者不是同一个量",
    }


def gci(
    values: Sequence[float],
    ratios: Sequence[float] | None = None,
    *,
    safety: float | None = None,
) -> dict[str, Any]:
    """:func:`richardson` 的显式别名（名字里带 GCI，便于报告引用）。"""
    return richardson(values, ratios=ratios, safety=safety)


def combine_type_a(terms: Iterable[Mapping[str, Any]]) -> float:
    """A 类合成：只累加 ``status == "assessed"`` 的 ``u``，平方和开根。

    缺数据项（``not_assessed``）**不是 0**，它表示"这项没测"；把它当 0
    会得到一个虚假的窄区间（R1）。
    """
    total = 0.0
    for term in terms:
        if term.get("status") != "assessed":
            continue
        value = term.get("u")
        if value is None:
            continue
        total += float(value) ** 2
    return math.sqrt(total)


def assert_same_protocol(records: Iterable[Mapping[str, Any]]) -> str | None:
    """变体之间 ``protocol_sha256`` 必须一致才允许合成。

    返回共享的 sha256（全为空时返回 ``None``）。D2：``light`` / ``tight`` 的
    ``protocol_sha256`` 不同，那是 **method variation**（B 类单边带），
    不是 repeatability（A 类可 RSS）——只许并列，不许合成。
    """
    grouped: dict[str, list[str]] = {}
    for record in records:
        if not isinstance(record, Mapping):
            continue
        sha = record.get("protocol_sha256") or record.get("sha256")
        if not sha:
            continue
        label = record.get("name") or record.get("run") or record.get("path") or "?"
        grouped.setdefault(str(sha), []).append(str(label))
    if len(grouped) > 1:
        detail = "; ".join(
            "%s ← %s" % (key[:12], ", ".join(sorted(labels)))
            for key, labels in grouped.items())
        raise ProtocolMismatch(
            "跨协议不允许合成（%d 个 protocol_sha256）：%s" % (len(grouped), detail))
    return next(iter(grouped)) if grouped else None


# --------------------------------------------------------------------------- #
# 内部工具
# --------------------------------------------------------------------------- #
def _log10_g(rows: Sequence[tuple], temperature: float) -> float:
    """一条（可能被截断/抽稀的）透射谱 → ``log10(G/G0)``。"""
    moments = shifted_moments(rows, temperature, 0.0)
    l0 = float(moments["L0"])
    if not math.isfinite(l0) or l0 <= 0.0:
        return math.nan
    return math.log10(l0)


def log10_conductance(run_dir: str | Path, *, temperature: float = 300.0) -> float:
    """run 目录 → ``log10(G/G0)``（读原生谱后积分）。

    给 :mod:`smj.metamorphic` 用：跨模块只走公开函数，不导入 ``_log10_g``
    这种需要调用方先自己 resolve 的私有工具。
    """
    _, rows = transport_rows(run_dir)
    return _log10_g(rows, temperature)


def _decimate(rows: Sequence[tuple], stride: int) -> list[tuple]:
    if stride <= 1:
        return list(rows)
    kept = list(rows[::stride])
    if kept and (len(rows) - 1) % stride:
        kept.append(rows[-1])
    return kept


def _truncate(rows: Sequence[tuple], half_width: float) -> list[tuple]:
    return [row for row in rows if abs(float(row[1])) <= half_width]


def _protocol_of(path: Any) -> str | None:
    try:
        from .provenance import load_run_spec

        spec = load_run_spec(path)
    except Exception:  # noqa: BLE001 - 缺 run_spec 是常态，不该拖垮预算
        return None
    if not spec:
        return None
    value = spec.get("protocol_sha256")
    return str(value) if value else None


def _variant_metric(path: Any, metric: str) -> float | None:
    root = Path(path)
    for relative in ("junction_analyze/results.json", "junction_analyze/analysis.json"):
        target = root / relative
        if not target.exists():
            continue
        try:
            payload = json.loads(target.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        cand = payload.get(metric)
        if cand is None and isinstance(payload.get("metrics"), Mapping):
            cand = payload["metrics"].get(metric)
        if cand is None:
            continue
        try:
            value = float(cand)
        except (TypeError, ValueError):
            continue
        if math.isfinite(value):
            return value
    return None


# --------------------------------------------------------------------------- #
# 各轴
# --------------------------------------------------------------------------- #
def _term_fermi(
    rows: Sequence[tuple], temperature: float, alignment_ev: float,
) -> dict[str, Any]:
    name = "fermi_alignment"
    if not math.isfinite(alignment_ev) or alignment_ev <= 0:
        raise ValueError("alignment uncertainty must be positive")
    plus, minus = (shifted_moments(rows, temperature, delta)
                   for delta in (alignment_ev, -alignment_ev))
    quad = fermi_quadrature(rows, temperature)
    step = quad["min_step_in_window_ev"]
    if (quad.get("ratio") is None or abs(quad["ratio"] - 1) > .02
            or not step or step > KB_EV_PER_K * temperature or
            any(abs(m["coverage"] - 1) > .01 or m["L0"] <= 0 for m in (plus, minus))):
        return _term_absent(name, "透射谱欠分辨或能量窗不足", "A")
    slope = (math.log10(plus["L0"]) - math.log10(minus["L0"])) / (2 * alignment_ev)
    if slope is None or not math.isfinite(float(slope)):
        return {"name": name, "class": "A", "status": "not_assessed",
                "reason": "d log10G/dE_F 非有限"}
    slope = float(slope)
    return {
        "name": name,
        "class": "A",
        "status": "assessed",
        "method": "sensitivity_transfer",
        "u": abs(slope) * alignment_ev,
        "detail": {
            "slope_dlog10G_per_eV": slope,
            "input_uncertainty_ev": alignment_ev,
            "inversion": [],
        },
    }


def _term_window(rows: Sequence[tuple], temperature: float) -> dict[str, Any]:
    name = "energy_window"
    half = min(abs(float(rows[0][1])), float(rows[-1][1]))
    kbt = KB_EV_PER_K * temperature
    if half <= 0.0 or half < 8.0 * kbt:
        return {"name": name, "class": "A", "status": "not_assessed",
                "reason": "可用半窗 %.3f eV 不足 8 kBT，窗截断误差无法估计" % half}
    values = []
    for fraction in WINDOW_FRACTIONS:
        truncated = _truncate(rows, half * fraction)
        values.append(_log10_g(truncated, temperature))
    if not all(math.isfinite(item) for item in values):
        return {"name": name, "class": "A", "status": "not_assessed",
                "reason": "截断后透射积分为 0 或非有限"}
    detail = richardson(values, ratios=(WINDOW_RATIO, WINDOW_RATIO))
    return {"name": name, "class": "A", "status": "assessed",
            "method": detail["method"], "u": detail["u"],
            "detail": {**detail, "half_width_ev": half}}


def _term_grid(rows: Sequence[tuple], temperature: float) -> dict[str, Any]:
    name = "landauer_integration"
    values = [
        _log10_g(_decimate(rows, stride), temperature)
        for stride in GRID_STRIDES
    ]
    if not all(math.isfinite(item) for item in values):
        return {"name": name, "class": "A", "status": "not_assessed",
                "reason": "抽稀后透射积分为 0 或非有限"}
    detail = richardson(values, ratios=(2.0, 2.0))
    return {"name": name, "class": "A", "status": "assessed",
            "method": detail["method"], "u": detail["u"],
            "detail": {**detail, "strides": list(GRID_STRIDES),
                       "scope": "仅 Landauer 后处理积分误差；DFT 侧的 η / MeshCutoff "
                                "求积误差需成对 run，不在此项"}}


def _term_kpoints(path, run_dir, temperature, baseline) -> dict[str, Any]:
    name = "k_points"
    if path is None:
        return {"name": name, "class": "A", "status": "not_assessed",
                "reason": "没有 k 点收敛数据（smj siesta-kconv）；该 run 未做 k 网格加密"}
    try:
        from .siesta.kconv import verified
        payload = verified(path, run_dir)
        if (payload["refined"]["identity"]["temperature_K"] != temperature
                or not math.isclose(payload["refined"]["G_over_G0"], 10 ** baseline)):
            raise ValueError("温度或基线电导不匹配")
        base = float(payload["base"]["G_over_G0"])
        refined = float(payload["refined"]["G_over_G0"])
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return {"name": name, "class": "A", "status": "not_assessed",
                "reason": "kconv 文件不可读或不完整：%s" % exc}
    if base <= 0.0 or refined <= 0.0:
        return {"name": name, "class": "A", "status": "not_assessed",
                "reason": "kconv 的 G/G0 ≤ 0，无法取对数"}
    detail = two_level_rect(math.log10(base), math.log10(refined))
    detail["source"] = str(path)
    return {"name": name, "class": "A", "status": "assessed",
            "method": detail["method"], "u": detail["u"], "detail": detail}


def _basis_protocol(path, temperature):
    spec = json.loads((Path(path) / "run_spec.json").read_bytes())
    cfg = spec["config"]
    molecule = dict(cfg["molecule"])
    molecule.pop("xyz", None)
    xyz = spec["molecule"]["sha256"]
    if not xyz or cfg["transport"]["temperature"] != temperature:
        raise ValueError("missing molecule or wrong temperature")
    basis = molecule.pop("opt_basis")
    if not basis or cfg["transport"].get("backend", "aitranss") != "aitranss":
        raise ValueError("expected an AIMS basis variant")
    return (xyz, molecule, cfg["electrode"], cfg["transport"], cfg.get("siesta")), basis


def _term_basis(
    variants: Sequence[Any], baseline: float, run_dir, temperature,
) -> dict[str, Any]:
    name = "basis_set"
    entries = []
    for item in variants:
        try:
            protocol, basis = _basis_protocol(run_dir, temperature)
            other, changed = _basis_protocol(item, temperature)
            if protocol != other or basis == changed:
                continue
            result = json.loads((Path(item) / "junction_analyze/results.json").read_bytes())
            if (result["temperature_K"] != temperature
                    or result.get("backend", "aitranss") not in ("aims", "aitranss")):
                continue
        except (OSError, KeyError, TypeError, ValueError, AttributeError):
            continue
        value = _variant_metric(item, METRIC)
        if value is None:
            continue
        entries.append({"path": str(item), "value": value,
                        "delta_log10": value - baseline,
                        "protocol_sha256": _protocol_of(item)})
    if not entries:
        return {"name": name, "class": "B", "status": "not_assessed",
                "reason": "缺少可核验的同体系、同温度、仅基组变化的变体（--variant light/tight）"}
    deltas = [entry["delta_log10"] for entry in entries]
    return {
        "name": name,
        "class": "B",
        "status": "assessed",
        "method": "method_variation",
        "band": {"low": min(deltas), "high": max(deltas)},
        "variants": entries,
        "note": "B 类单边带：只并列、不进 u_A、不与 A 类合并（D1/D2）",
    }


def _term_absent(name: str, reason: str, cls: str = "B") -> dict[str, Any]:
    return {"name": name, "class": cls, "status": "not_assessed", "reason": reason}


# --------------------------------------------------------------------------- #
# 预算装配
# --------------------------------------------------------------------------- #
def budget(
    run_dir: Any,
    *,
    variants: Sequence[Any] = (),
    kconv: Any | None = None,
    temperature: float = 300.0,
    alignment_uncertainty_ev: float = DEFAULT_ALIGNMENT_UNCERTAINTY_EV,
    output: Any | None = None,
) -> dict[str, Any]:
    """一个 run（+ 同源变体）→ 两栏不确定度预算。

    ``variants`` 只用于 **B 类**（基组档等），进 ``type_b`` 的单边带；
    A 类的 k 点需要 ``kconv`` 文件，E_F 对齐 / 能量窗 / 积分网格从
    ``TE.dat`` 或 ``transmission.tsv`` 直接派生。缺数据的轴写 ``not_assessed``。
    """
    te_path, rows = transport_rows(run_dir)
    if len(rows) < 3:
        raise SmjError("透射谱点数不足（%d），无法做不确定度预算" % len(rows))

    baseline_log10 = _log10_g(rows, temperature)
    if not math.isfinite(baseline_log10):
        raise SmjError("基线 log10(G/G0) 非有限，无法做预算")

    warnings: list[str] = []
    kbt = KB_EV_PER_K * temperature
    if abs(float(rows[-1][1]) - float(rows[0][1])) < 8.0 * kbt:
        warnings.append("透射谱能量范围不足 8 kBT，窗截断项可能不可靠")

    type_a = [
        _term_fermi(rows, temperature, alignment_uncertainty_ev),
        _term_window(rows, temperature),
        _term_grid(rows, temperature),
        _term_kpoints(kconv, run_dir, temperature, baseline_log10),
        _term_absent(
            "siesta_quadrature",
            "η（电子温度）与 MeshCutoff 的求积误差需要成对 run；"
            "TE.dat 本身无法反推，其余轴不得替代",
            cls="A"),
    ]
    type_b = [
        _term_basis(variants, baseline_log10, run_dir, temperature),
        _term_absent("cluster_size",
                     "团簇尺寸属物理漂移（G 不单调、T(E) 峰可能还原），"
                     "须另给 37/60 Au 对照 run，不能由单 run 派生"),
        _term_absent("functional",
                     "泛函误差只能由 benchmark 论文带给出（4×–226×），本 run 无法自证"),
        _term_absent("anchoring_chemistry",
                     "锚定化学误差同属 B 类，需与实验/benchmark 对账，本 run 无法自证"),
    ]

    records = [{"name": "baseline", "path": str(run_dir),
                "protocol_sha256": _protocol_of(run_dir)}]
    for item in variants:
        records.append({"name": str(item), "path": str(item),
                        "protocol_sha256": _protocol_of(item)})
    distinct = {rec["protocol_sha256"] for rec in records if rec["protocol_sha256"]}
    protocol = {
        "baseline": records[0]["protocol_sha256"],
        "variants": [rec for rec in records[1:]],
        "consistent": len(distinct) <= 1,
        "note": ("不同 protocol_sha256 = method variation（D2），只并列不合成"
                 if len(distinct) > 1 else "同一协议"),
    }
    if len(distinct) > 1:
        warnings.append("变体与基线协议不同，基组差只能作 B 类单边带")
        try:
            assert_same_protocol(records)
        except ProtocolMismatch:
            pass  # B 类本来就不合成，这里只是把结论写进 protocol 块

    assessed_a = [term for term in type_a if term["status"] == "assessed"]
    if len(assessed_a) < 3:
        warnings.append(
            "A 类只有 %d 项有数；未评估项不是 0，报告的区间下界因此偏窄"
            % len(assessed_a))

    result = {
        "schema": SCHEMA,
        "run": str(run_dir),
        "te_path": str(te_path),
        "metric": METRIC,
        "temperature_K": temperature,
        "baseline": {
            "log10_G_over_G0": baseline_log10,
            "G_over_G0": 10.0 ** baseline_log10,
            "points": len(rows),
        },
        "type_a": {
            "u_combined": combine_type_a(type_a),
            "terms": type_a,
            "rule": "u_A = sqrt(Σ u_i²)；只累加 assessed 项，not_assessed 不当 0",
        },
        "type_b": {
            "terms": type_b,
            "rule": "单边带逐项列出，不与 A 类合并，不进 u_combined",
        },
        "protocol": protocol,
        "warnings": warnings,
    }
    if output is not None:
        write_budget(result, output)
    return result


def write_budget(result: Mapping[str, Any], path: Any) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)
    temporary = target.with_name(target.name + ".tmp")
    temporary.write_text(text + "\n", encoding="utf-8", newline="\n")
    temporary.replace(target)
    return target


def render_markdown(result: Mapping[str, Any]) -> str:
    """预算的紧凑人读版（报告正式排版留给 C2）。"""
    baseline = result.get("baseline", {})
    lines = ["# 不确定度预算", ""]
    lines.append("- run：`%s`" % result.get("run"))
    lines.append("- 指标：`%s`，T = %.1f K"
                 % (result.get("metric"), float(result.get("temperature_K", 300.0))))
    lines.append("- 基线：log10(G/G0) = %.4f（G/G0 = %.4g）"
                 % (float(baseline.get("log10_G_over_G0", math.nan)),
                    float(baseline.get("G_over_G0", math.nan))))
    lines.append("")
    lines.append("## A 类（可 RSS）")
    lines.append("")
    lines.append("| 轴 | 状态 | 方法 | u（dex） |")
    lines.append("| --- | --- | --- | --- |")
    for term in result.get("type_a", {}).get("terms", []):
        unit = "dex" if term.get("status") == "assessed" else "—"
        value = term.get("u")
        lines.append("| %s | %s | %s | %s |" % (
            term.get("name"), term.get("status"), term.get("method", "—"),
            ("%.4g" % float(value)) if value is not None else unit))
    lines.append("")
    lines.append("`u_A = sqrt(Σ u_i²) = %.4g dex`"
                 % float(result.get("type_a", {}).get("u_combined", 0.0)))
    lines.append("")
    lines.append("## B 类（单边带，不合成）")
    lines.append("")
    for term in result.get("type_b", {}).get("terms", []):
        band = term.get("band")
        if band:
            text = "[%+.3f, %+.3f] dex" % (band["low"], band["high"])
        else:
            text = "not_assessed——%s" % term.get("reason", "")
        lines.append("- **%s**：%s" % (term.get("name"), text))
    warnings = result.get("warnings") or []
    if warnings:
        lines.append("")
        lines.append("## 提醒")
        lines.append("")
        lines.extend("- %s" % item for item in warnings)
    lines.append("")
    return "\n".join(lines)
