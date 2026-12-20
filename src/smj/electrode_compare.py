"""有限簇电极与半无限电极的 G/G0 对比（P1-1）。

只读两个已收齐的 run，输出三样东西：

* 协议对照表：背板、输入几何、锚定、电极表示、能量窗、温度、色散、接触；
* 数值表：积分电导 G(T)/G0 及其比值，另列 T(E_F)；
* 口径警告：哪些差异使比值只能定性。

它不重算输运，也不把跨背板的比值当作实验验证；物理判定仍以各 run 自己的
``review`` 为准。
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

SCHEMA = "smj.electrode-compare.v1"

#: 电导量子，2e^2/h（S）。
G0_S = 2 * 1.602176634e-19 ** 2 / 6.62607015e-34

#: 有限簇/半无限对比里逐字段对照的列。
FIELDS: tuple[tuple[str, str], ...] = (
    ("backend", "背板"),
    ("molecule_sha256", "输入几何 sha256"),
    ("anchors", "锚定（左/右）"),
    ("electrode", "电极表示"),
    ("energy_window", "能量窗"),
    ("temperature_K", "温度 (K)"),
    ("vdw", "色散"),
    ("functional", "泛函"),
    ("basis", "基组"),
    ("kmesh", "横向 k 网格"),
    ("contact", "接触几何"),
    ("protocol_sha256", "协议指纹"),
)

#: 字段不一致时的口径警告；``{f}``/``{s}`` 是两边的显示值。
_CAVEATS: dict[str, str] = {
    "backend": "背板不同（{f} vs {s}）：有限簇与周期半无限是两种电极表示，"
               "G 的比值不是纯异构体比值，不能直接当作实验对照。",
    "molecule_sha256": "输入几何 sha256 不同（{f} vs {s}）：两 run 不是同一结构，"
                       "差异不能归因于电极表示。",
    "anchors": "锚定不同（{f} vs {s}）：接触化学不同，G 不可直接比。",
    "electrode": "电极表示不同（{f} vs {s}）。",
    "energy_window": "能量窗/步长不同（{f} vs {s}）：T(E_F) 的取样精度不同。",
    "temperature_K": "温度不同（{f} vs {s}）：展宽不同，G 不可直接比。",
    "vdw": "色散开关不同（{f} vs {s}）：接触距离与耦合会系统偏移。",
    "functional": "泛函不同（{f} vs {s}）。",
    "basis": "基组不同（{f} vs {s}）。",
    "kmesh": "横向 k 网格不同（{f} vs {s}）：半无限电极的横向采样不同。",
    "contact": "接触几何不同（{f} vs {s}）：位点/高度变化本身就会改 G。",
    "protocol_sha256": "协议指纹不同（{f} vs {s}）：至少一处协议字段不一致。",
}


def _read_json(path: Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError("%s is not valid JSON: %s" % (path, exc)) from exc


def _results_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.is_file():
        if candidate.name != "results.json":
            raise ValueError("expected junction_analyze/results.json, got %s" % candidate)
        return candidate
    for child in (candidate / "junction_analyze" / "results.json",
                  candidate / "results.json"):
        if child.is_file():
            return child
    raise ValueError("no junction_analyze/results.json under %s" % candidate)


def _review_verdict(review: dict[str, Any] | None) -> str | None:
    if not review:
        return None
    direct = review.get("physics_verdict")
    if isinstance(direct, str):
        return direct
    nested = review.get("siesta")
    if isinstance(nested, dict) and isinstance(nested.get("physics_verdict"), str):
        return nested["physics_verdict"]
    return None


def _fermi_ev(data: dict[str, Any]) -> float | None:
    value = data.get("fermi_eV")
    if value is not None:
        return float(value)
    nearest = data.get("fermi_nearest")
    if isinstance(nearest, dict) and nearest.get("E_Hartree") is not None:
        # AIMS 路线记录的是绝对 Hartree；换算只为显示，不用于跨码比较。
        return float(nearest["E_Hartree"]) * 27.211386245988
    return None


def _window_text(transport: dict[str, Any], backend: str) -> dict[str, Any] | None:
    window = transport.get("energy_window")
    if window is None:
        return None
    unit = transport.get("energy_window_unit")
    if not unit:
        # 旧 AIMS 配置的三元组是 Hartree 绝对能量；TranSIESTA 配置是相对 E_F 的 eV。
        unit = "Hartree" if backend != "transiesta" else "eV"
    return {"values": list(window), "unit": str(unit)}


def _electrode_text(backend: str, spec: dict[str, Any]) -> str:
    config = spec.get("config", {})
    electrode = config.get("electrode", {})
    if backend == "transiesta":
        siesta = config.get("siesta", {})
        cell = siesta.get("electrode") if isinstance(siesta.get("electrode"), dict) else {}
        in_plane = cell.get("in_plane")
        principal = cell.get("principal_layers")
        slab = cell.get("slab_layers")
        parts = ["periodic"]
        if principal is not None or slab is not None:
            parts.append("principal=%s / slab=%s" % (principal, slab))
        if in_plane:
            parts.append("in-plane=%s×%s" % tuple(in_plane[:2]))
        return ", ".join(parts)
    cluster = electrode.get("library_cluster")
    atoms = electrode.get("au_per_electrode")
    if cluster:
        return "cluster: %s" % cluster
    if atoms:
        return "cluster: %s atoms/electrode" % atoms
    return "cluster"


def _contact_text(results: dict[str, Any]) -> str | None:
    contacts = results.get("contacts")
    if not isinstance(contacts, dict):
        return None
    sides = contacts.get("contacts")
    if not isinstance(sides, dict):
        return None
    pieces: list[str] = []
    for side in ("left", "right"):
        entry = sides.get(side)
        if not isinstance(entry, dict):
            continue
        motif = entry.get("motif") or entry.get("final_site")
        site = entry.get("final_site") or entry.get("site")
        if motif or site:
            pieces.append("%s/%s" % (motif or "—", site or "—"))
    return " → ".join(pieces) if pieces else None


def _fermi_value(run_dir, backend):
    from .analysis import transport_rows
    try:
        _, rows = transport_rows(run_dir, backend)
    except FileNotFoundError:
        return None, None
    for i, (_, energy, value) in enumerate(rows):
        if abs(energy) <= 1e-12:
            return value, "sampled"
        if energy > 0 and i:
            _, previous, left = rows[i - 1]
            if previous < 0:
                return left - previous * (value - left) / (energy - previous), "linear interpolation"
    return None, None


def load_run(path: str | Path) -> dict[str, Any]:
    """读取一个 run 的协议与 E_F 处输运量；缺 results.json 时报错。"""
    source = _results_path(path)
    run_dir = source.parent.parent if source.parent.name == "junction_analyze" else source.parent
    data = _read_json(source)
    spec_path = run_dir / "run_spec.json"
    spec = _read_json(spec_path) if spec_path.is_file() else {}
    review_path = run_dir / "review.json"
    review = _read_json(review_path) if review_path.is_file() else None

    backend = data.get("backend")
    if not isinstance(backend, str):
        backend = "transiesta" if "G_over_G0" in data else "aims"

    conductance = data.get("G_over_G0", data.get("L0"))
    if conductance is None:
        raise ValueError("%s is missing G_over_G0/L0" % source)
    conductance = float(conductance)
    transmission, method = _fermi_value(run_dir, backend)

    config = spec.get("config", {})
    transport = config.get("transport", {})
    electrode = config.get("electrode", {})
    siesta = config.get("siesta", {})
    molecule = spec.get("molecule", {})
    software = spec.get("software", {})

    anchors = [electrode.get("left_anchor"), electrode.get("right_anchor")]
    if backend == "transiesta":
        kmesh = siesta.get("tbtrans_kgrid") or siesta.get("electrode_kgrid")
    else:
        kmesh = None

    protocol = {
        "backend": backend,
        "molecule_sha256": molecule.get("sha256"),
        "anchors": " / ".join(str(a) if a is not None else "—" for a in anchors),
        "electrode": _electrode_text(backend=backend, spec=spec),
        "energy_window": _window_text(transport, backend),
        "temperature_K": data.get("temperature_K", transport.get("temperature")),
        "vdw": None if backend == "transiesta" else electrode.get("vdw"),
        "functional": (config.get("molecule", {}) or {}).get("opt_functional")
        if backend != "transiesta" else None,
        "basis": (config.get("molecule", {}) or {}).get("opt_basis")
        if backend != "transiesta" else None,
        "kmesh": list(kmesh) if kmesh else None,
        "contact": _contact_text(data),
        "protocol_sha256": spec.get("protocol_sha256"),
        "smj_version": software.get("smj"),
    }

    return {
        "path": str(source),
        "run_dir": str(run_dir),
        "name": run_dir.name,
        "backend": backend,
        "protocol": protocol,
        "results": {
            "G_over_G0": conductance,
            "transmission_at_fermi": transmission,
            "ef_evaluation": method,
            "G_S": conductance * G0_S,
            "fermi_eV": _fermi_ev(data),
            "S_uV_per_K": data.get("S_uV_per_K"),
            "k_e_pW_per_K": data.get("k_e_pW_per_K"),
            "ZT_electronic": data.get("ZT_electronic"),
            "thermal_window": data.get("thermal_window"),
            "fermi_quadrature": data.get("fermi_quadrature"),
            "physical_verdict": data.get("physical_verdict") or _review_verdict(review),
            "warnings": list(data.get("warnings") or []),
        },
    }


def _display(key: str, value: Any) -> str:
    if value is None:
        return "—"
    if isinstance(value, bool):
        return "是" if value else "否"
    if key in ("molecule_sha256", "protocol_sha256") and isinstance(value, str):
        return value[:12] + "…" if len(value) > 12 else value
    if key == "energy_window" and isinstance(value, dict):
        values = ", ".join("%g" % v for v in value.get("values", []))
        return "[%s] %s" % (values, value.get("unit", ""))
    if isinstance(value, float):
        return "%.6g" % value
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(str(v) for v in value) + "]"
    return str(value)


def _matches(key: str, left: Any, right: Any) -> bool | None:
    if left is None or right is None:
        return None
    if key == "temperature_K":
        try:
            return abs(float(left) - float(right)) < 1e-6
        except (TypeError, ValueError):
            return None
    if key == "energy_window":
        if not isinstance(left, dict) or not isinstance(right, dict):
            return None
        if left.get("unit") != right.get("unit"):
            return False
        try:
            return [float(v) for v in left["values"]] == [float(v) for v in right["values"]]
        except (KeyError, TypeError, ValueError):
            return None
    if key == "kmesh":
        return list(left) == list(right)
    return left == right


def _comparison_class(finite: dict[str, Any], semi: dict[str, Any]) -> str:
    """背板/几何/锚定任一不同，就只能定性。"""
    if finite["backend"] != semi["backend"]:
        return "qualitative_only"
    for key in ("molecule_sha256", "anchors", "temperature_K"):
        if _matches(key, finite["protocol"][key], semi["protocol"][key]) is False:
            return "qualitative_only"
    return "same_method"


def compare(finite: str | Path | dict[str, Any],
            semi: str | Path | dict[str, Any]) -> dict[str, Any]:
    """对比一个有限簇 run 与一个半无限 run；返回可 JSON 化的 payload。"""
    left = finite if isinstance(finite, dict) else load_run(finite)
    right = semi if isinstance(semi, dict) else load_run(semi)

    fields: list[dict[str, Any]] = []
    caveats: list[str] = []
    unverifiable: list[str] = []
    for key, label in FIELDS:
        value_f = left["protocol"].get(key)
        value_s = right["protocol"].get(key)
        match = _matches(key, value_f, value_s)
        fields.append({
            "key": key,
            "label": label,
            "finite": value_f,
            "semi": value_s,
            "display_finite": _display(key, value_f),
            "display_semi": _display(key, value_s),
            "match": match,
        })
        if match is False and key in _CAVEATS:
            caveats.append(_CAVEATS[key].format(
                f=fields[-1]["display_finite"], s=fields[-1]["display_semi"]))
        elif match is None and key != "protocol_sha256":
            unverifiable.append(label)

    g_f = float(left["results"]["G_over_G0"])
    g_s = float(right["results"]["G_over_G0"])
    ratio = (g_s / g_f) if g_f else None
    delta_dex = math.log10(ratio) if ratio and ratio > 0 else None
    quantities = {
        "G_over_G0": {
            "finite": g_f,
            "semi": g_s,
            "ratio_semi_over_finite": ratio,
            "delta_dex": delta_dex,
        },
        "transmission_at_fermi": {"finite": left["results"]["transmission_at_fermi"],
                                  "semi": right["results"]["transmission_at_fermi"]},
    }

    caveats.append(
        "有限簇的离散共振与半无限的连续态不应逐点比较；只把 E_F 附近的积分量"
        "G(T)/G0 当作数量级检查。T(E_F) 取自原谱，双自旋通道按 G0 取平均。")
    if right["backend"] == "transiesta":
        caveats.append(
            "TranSIESTA 路线是否启用色散需查 FDF；本工具只读配置，不验证实现。")

    comparison_class = _comparison_class(left, right)
    return {
        "schema": SCHEMA,
        "finite": left,
        "semi": right,
        "fields": fields,
        "quantities": quantities,
        "caveats": caveats,
        "unverifiable": unverifiable,
        "comparison_class": comparison_class,
    }


def render_markdown(payload: dict[str, Any]) -> str:
    """把 compare() 的 payload 渲染成 markdown（不写文件）。"""
    finite = payload["finite"]
    semi = payload["semi"]
    lines = [
        "## 有限簇 vs 半无限电极：%s vs %s" % (finite["name"], semi["name"]),
        "",
        "> 这是方法间的一致性检查，不是实验验证；物理判定仍以各 run 的 review 为准。",
        "",
        "### 协议对照",
        "",
        "| 字段 | 有限簇 (%s) | 半无限 (%s) | 一致 |" % (
            finite["backend"], semi["backend"]),
        "| --- | --- | --- | --- |",
    ]
    for field in payload["fields"]:
        match = field["match"]
        mark = "✓" if match is True else ("✗" if match is False else "—")
        lines.append("| %s | %s | %s | %s |" % (
            field["label"], field["display_finite"], field["display_semi"], mark))
    lines += ["", "### 数值", "",
              "| 量 | 有限簇 | 半无限 | 半无限/有限簇 | 差 (dex) |",
              "| --- | --- | --- | --- | --- |"]
    g = payload["quantities"]["G_over_G0"]
    ratio = g["ratio_semi_over_finite"]
    delta = g["delta_dex"]
    lines.append("| G(T)/G0 | %.6g | %.6g | %s | %s |" % (
        g["finite"], g["semi"],
        "%.4g×" % ratio if ratio is not None else "—",
        "%+.3f" % delta if delta is not None else "—"))
    def point(run):
        values = run["results"]
        t = values["transmission_at_fermi"]
        return "—" if t is None else "%.6g (%s)" % (t, values["ef_evaluation"])

    lines.append("| T(E_F) | %s | %s | — | — |" % (point(finite), point(semi)))
    lines.append("| G (S) | %.6g | %.6g | — | — |" % (
        finite["results"]["G_S"], semi["results"]["G_S"]))
    lines.append("| 物理判定 | %s | %s | — | — |" % (
        finite["results"].get("physical_verdict") or "—",
        semi["results"].get("physical_verdict") or "—"))
    lines += ["", "### 口径警告", ""]
    lines += ["- %s" % caveat for caveat in payload["caveats"]]
    if payload.get("unverifiable"):
        lines += ["", "未核对字段（一侧缺失）：%s" % "、".join(payload["unverifiable"])]
    lines += ["", "### 结论", ""]
    if payload["comparison_class"] == "qualitative_only":
        lines.append(
            "**仅定性**：两 run 的背板/电极表示不同，G 比值只能回答"
            "“半无限化是否改变数量级”，不能作为实验对照，也不改变任何 run 的判定。")
    else:
        lines.append(
            "**同方法可比**：仍须核对能量窗、接触几何与 k 网格；"
            "这是数值一致性检查，不是实验验证。")
    return "\n".join(lines) + "\n"
