"""接触构型的计划与对照：先规划合法矩阵，再看弛豫后实际形成的是什么。

两个动作都**不提交作业**：

- :func:`build_contact_plan` / :func:`write_contact_plan` 只写变体 ``smj.yaml`` 与
  ``scan.json``（复用 :mod:`smj.scan`），执行留给
  ``python scripts/scan_convergence.py run scan/scan.json --yes``；
- :func:`compare_runs` 只读已收集的 run，产出逐 run 对照表。

关键区分（本模块存在的理由）：

- ``intended``：relax 阶段 ``geometry.json["contacts"]`` 里写的 motif/site/height，
  即「我们以为摆出来的是什么」；
- ``achieved``：relax 后 ``contacts.json`` 审计出的 ``final_site`` 与 ``migrated``，
  即「弛豫之后实际贴在哪里」。

``migrated`` 必须显式标注：否则 ``flat`` 与 ``adatom`` 的对照可能悄悄变成
「两个都没接触上」或「两个都迁移到了 hollow」。同样，协议指纹（自旋、展宽、
TBtrans k 网格、上游文件 sha256）不一致的 run 只报数、不参与排序——跨协议比较
等于换方法，`smj thermal-compare` 与 `smj siesta-kconv` 已确立这个口径。

本模块**不给「最优接触」结论**，也不写 ``physics_verdict``：接触构型优劣需要
物理裁决，这里只提供可复核的对照证据。
"""
from __future__ import annotations

import hashlib
import json
import math
import statistics
from pathlib import Path

from ..config import ConfigError, load_config
from ..scan import (
    DEFAULT_TOL,
    ScanError,
    build_plan,
    load_manifest,
    run_dir_for,
    write_plan,
)
from .geometry import build_electrode
from .io import read_json

SCHEMA = "smj.siesta-contacts.v1"
#: 缺省变体上限：每个变体都是一次完整六阶段链（含集群作业）。
DEFAULT_MAX_VARIANTS = 32
#: ``siesta.contact.<side>.motif`` 的合法取值（与 geometry._contact 一致）。
MOTIFS = ("flat", "adatom", "trimer", "pyramid")
#: flat 接触的位点（与 geometry._flat_sites 一致）。
FLAT_SITES = ("top", "bridge", "fcc", "hcp")
#: 非 flat 的位点由几何固定，不接受用户指定。
FIXED_SITES = {"adatom": "apex", "trimer": "center", "pyramid": "apex"}
#: ``siesta.contact`` 轴前缀。
CONTACT = "siesta.contact"


def _dedupe(values: list) -> list:
    seen: list = []
    for value in values:
        if value not in seen:
            seen.append(value)
    return seen


def parse_motifs(text: str) -> list[str]:
    """``flat,adatom`` → ``["flat", "adatom"]``（去重、保序、拒未知值）。"""
    values = _dedupe([part.strip() for part in str(text).split(",") if part.strip()])
    if not values:
        raise ScanError("--motif 没有取值；可用：%s" % ", ".join(MOTIFS))
    unknown = [value for value in values if value not in MOTIFS]
    if unknown:
        raise ScanError("未知 motif %s；可用：%s" % (", ".join(unknown), ", ".join(MOTIFS)))
    return values


def parse_heights(text: str) -> list[float]:
    """``2.2,2.35`` → ``[2.2, 2.35]``；非法或非正值直接报错。"""
    raw = [part.strip() for part in str(text).split(",") if part.strip()]
    if not raw:
        raise ScanError("--height 没有取值（单位 Å）")
    heights: list[float] = []
    for item in raw:
        try:
            value = float(item)
        except ValueError:
            raise ScanError("--height 必须是数字（Å），收到 %r" % item) from None
        if not math.isfinite(value) or value <= 0:
            raise ScanError("--height 必须有限且 > 0，收到 %r" % item)
        heights.append(value)
    return _dedupe(heights)


def parse_sites(text: str) -> list[str]:
    """``top,bridge`` → ``["top", "bridge"]``。"""
    values = _dedupe([part.strip() for part in str(text).split(",") if part.strip()])
    if not values:
        raise ScanError("--site 没有取值；可用：%s" % ", ".join(FLAT_SITES))
    unknown = [value for value in values if value not in FLAT_SITES]
    if unknown:
        raise ScanError("未知 flat 位点 %s；可用：%s"
                        % (", ".join(unknown), ", ".join(FLAT_SITES)))
    return values


def _baseline(config_path: Path) -> tuple[object, dict]:
    """读基线配置与电极几何；backend 必须是 transiesta。"""
    try:
        config = load_config(Path(config_path))
    except ConfigError as exc:
        raise ScanError("基线配置读不了：%s" % exc) from exc
    if config.transport.backend != "transiesta":
        raise ScanError(
            "smj contacts 只支持 SIESTA/TranSIESTA 的接触配置"
            "（transport.backend: transiesta，当前是 %r）" % config.transport.backend)
    try:
        electrode = build_electrode(config.siesta)
    except ValueError as exc:
        raise ScanError("基线电极几何不合法：%s" % exc) from exc
    return config, electrode


def _check_footprint(motifs: list[str], in_plane) -> None:
    """trimer/pyramid 的足迹在 min(nx, ny) < 2 时会与周期像重叠。"""
    nx, ny = in_plane
    bad = [motif for motif in motifs if motif in ("trimer", "pyramid")]
    if bad and min(nx, ny) < 2:
        raise ScanError(
            "%s 接触需要电极 in_plane 的 min(nx, ny) >= 2（当前 %dx%d）；"
            "小胞里 tip 三重/四重足迹会和周期像重叠，计划阶段就拒绝" % (
                "/".join(bad), nx, ny))


def _mirror(config: dict) -> None:
    """``--side both``：把左电极接触整段复制到右电极。"""
    siesta = config.setdefault("siesta", {})
    if not isinstance(siesta, dict):
        raise ScanError("配置里的 siesta 段不是 mapping")
    contact = siesta.setdefault("contact", {})
    if not isinstance(contact, dict):
        raise ScanError("siesta.contact 不是 mapping")
    left = contact.get("left")
    if isinstance(left, dict):
        contact["right"] = json.loads(json.dumps(left))


def _normalize_sites(config: dict) -> None:
    """非 flat motif 的位点由几何固定，覆盖基线配置里遗留的 site。

    基线配置常写着 ``contact.left.site: top``（真实 bpy 配置就是这样）；只换
    motif 时 adatom 会带着 ``site: top`` 进 prepare，直到 junction_relax 才报
    ``adatom contact requires local site apex``——在计划阶段就改掉。
    """
    siesta = config.get("siesta")
    contact = siesta.get("contact") if isinstance(siesta, dict) else None
    if not isinstance(contact, dict):
        return
    for entry in contact.values():
        if not isinstance(entry, dict):
            continue
        motif = entry.get("motif")
        if not isinstance(motif, str):
            continue
        fixed = FIXED_SITES.get(motif)
        if fixed is not None:
            entry["site"] = fixed
        elif motif == "flat" and entry.get("site") not in FLAT_SITES:
            entry["site"] = "top"


def _compose(*hooks):
    """按顺序执行 mutate 钩子；``build_plan`` 只接受单个 mutate。"""
    def run(config: dict) -> None:
        for hook in hooks:
            if hook is not None:
                hook(config)
    return run


def build_contact_plan(config_path: Path, *, motifs: list[str], heights: list[float],
                       sites: list[str] | None = None, side: str = "both",
                       out_dir: Path, max_variants: int = DEFAULT_MAX_VARIANTS) -> dict:
    """校验并展开接触矩阵（纯计算，不落盘）。

    ``side="both"``（默认）只在左电极写轴，写出前再把 ``contact.left`` 整段复制到
    ``contact.right``；``"left"``/``"right"`` 只改对应一侧。
    """
    if side not in ("left", "right", "both"):
        raise ScanError("--side 只能是 left / right / both，收到 %r" % side)
    config, electrode = _baseline(config_path)
    motifs = _dedupe([str(motif) for motif in motifs])
    unknown = [motif for motif in motifs if motif not in MOTIFS]
    if unknown:
        raise ScanError("未知 motif %s；可用：%s" % (", ".join(unknown), ", ".join(MOTIFS)))
    if not heights:
        raise ScanError("--height 至少给一个值")
    if sites and any(motif != "flat" for motif in motifs):
        fixed = "、".join("%s→%s" % (motif, FIXED_SITES[motif]) for motif in motifs
                         if motif in FIXED_SITES)
        raise ScanError(
            "--site 只对 flat 接触有效；%s 的位点由几何固定（%s）。"
            "要么去掉 --site，要么把 --motif 限制为 flat" % (fixed, "、".join(
                ["flat→top/bridge/fcc/hcp"])))
    sites = _dedupe([str(site) for site in sites]) if sites else None
    if sites:
        unknown = [site for site in sites if site not in FLAT_SITES]
        if unknown:
            raise ScanError("未知 flat 位点 %s；可用：%s"
                            % (", ".join(unknown), ", ".join(FLAT_SITES)))
    _check_footprint(motifs, electrode["in_plane"])

    axes_side = side if side != "both" else "left"
    axes = [("%s.%s.motif" % (CONTACT, axes_side), motifs),
            ("%s.%s.height" % (CONTACT, axes_side), heights)]
    if sites:
        axes.append(("%s.%s.site" % (CONTACT, axes_side), sites))
    count = len(motifs) * len(heights) * (len(sites) if sites else 1)
    if count > max_variants:
        raise ScanError(
            "计划里有 %d 个变体，超过上限 %d；每个变体是一次完整六阶段链"
            "（含集群作业）。先缩小 --motif/--height/--site，或用 --max-variants "
            "显式提高上限" % (count, max_variants))
    mutate = _compose(_normalize_sites, _mirror if side == "both" else None)
    plan = build_plan(Path(config_path), axes, Path(out_dir), mutate=mutate)
    plan["study"] = {"kind": "contacts", "side": side, "motifs": motifs,
                     "heights": heights, "sites": sites,
                     "in_plane": list(electrode["in_plane"])}
    return plan


def write_contact_plan(plan: dict) -> Path:
    """写变体配置 + scan.json；返回清单路径。"""
    manifest = write_plan(plan)
    data = json.loads(manifest.read_text(encoding="utf-8"))
    data["study"] = plan["study"]
    manifest.write_text(json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
                        encoding="utf-8", newline="\n")
    return manifest


def render_plan(plan: dict, manifest: Path) -> str:
    """计划的人读视图（变体表 + 下一步命令 + 成本提示）。"""
    study = plan.get("study") or {}
    lines = ["接触矩阵计划: %s（%d 个变体，电极 in_plane %s）"
             % (manifest, len(plan["variants"]),
                "x".join(str(n) for n in study.get("in_plane", [])))]
    header = ["变体"] + [axis["key"] for axis in plan["axes"]]
    lines.append(" | ".join(header))
    lines.append(" | ".join("---" for _ in header))
    for variant in plan["variants"]:
        cells = [variant["name"]]
        cells += ["%s" % variant["values"].get(axis["key"]) for axis in plan["axes"]]
        lines.append(" | ".join(cells))
    lines.append("")
    lines.append("尚未提交任何作业。每个变体是一次完整链（分子→电极→结弛豫→"
                 "TranSIESTA→TBtrans→分析）。")
    lines.append("下一步: python scripts/scan_convergence.py run %s --yes" % manifest)
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# 对照：只读已收集的 run
# --------------------------------------------------------------------------- #
def _read_json(path: Path) -> object:
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _contact_fields(entry: dict) -> dict:
    return {key: entry.get(key) for key in
            ("final_site", "initial_site", "motif", "migrated", "coordination",
             "anchor_id", "anchor_element", "neighbors", "initial_neighbors")}


def _intended_fields(entry: dict) -> dict:
    return {key: entry.get(key) for key in ("motif", "site", "height_A", "anchor_id")}


def _digest(payload: object) -> str:
    encoded = json.dumps(payload, sort_keys=True, ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()[:12]


def collect_run(path: Path, *, geometry_only=False) -> dict:
    """读一个 run 的接触状态、电导与协议指纹；缺什么标什么，不伪造。"""
    run = Path(path)
    relax = run / "siesta_junction_relax"
    record: dict = {"run": run.name, "run_dir": str(run), "status": "missing",
                    "intended": {}, "achieved": {}, "gates": {},
                    "warnings": [], "issues": [], "missing": []}
    # Reuse receipts bind final_geometry.json, not a possible stale original guess.
    reuse_geometry = geometry_only and (relax / "reuse.json").is_file()

    def read_local(name):
        if geometry_only and (relax / name).is_file():
            return read_json(relax / name)
        return _read_json(relax / name)

    geometry = read_local("final_geometry.json" if reuse_geometry else "geometry.json")
    if geometry is None and (relax / "reuse.json").is_file():
        geometry = _read_json(relax / "final_geometry.json")
    if isinstance(geometry, dict):
        contacts = geometry.get("contacts")
        if isinstance(contacts, dict):
            record["intended"] = {side: _intended_fields(contacts.get(side) or {})
                                  for side in ("left", "right")}
    else:
        record["missing"].append("siesta_junction_relax/geometry.json")

    report = read_local("contacts.json")
    # A geometry-only audit must not backfill a missing interface with an old
    # transport result, even if the latter happens to exist on disk.
    results = None if geometry_only else _read_json(run / "junction_analyze" / "results.json")
    if not isinstance(report, dict) and isinstance(results, dict):
        # 旧 run 只留了 results.json 里的 contacts 段。
        contacts = results.get("contacts")
        if isinstance(contacts, dict):
            report = {"passed": None, "issues": [], "contacts": contacts}
    if isinstance(report, dict):
        contacts = report.get("contacts")
        if isinstance(contacts, dict):
            record["achieved"] = {side: _contact_fields(contacts.get(side) or {})
                                  for side in ("left", "right")}
        record["relax_passed"] = report.get("passed")
        record["coordination_cutoff_A"] = report.get("coordination_cutoff_A")
        issues = report.get("issues")
        record["issues"] = list(issues) if isinstance(issues, list) else []
    else:
        record["missing"].append("siesta_junction_relax/contacts.json")

    if geometry_only:
        if record["intended"] or record["achieved"]:
            record["status"] = "partial"
        return record
    if isinstance(results, dict):
        record["gates"] = {key: results.get(key) for key in
                           ("G_over_G0", "G_S", "fermi_eV", "smearing_eV", "spin",
                            "temperature_K", "physical_verdict")}
        warnings = results.get("warnings")
        record["warnings"] = list(warnings) if isinstance(warnings, list) else []
        spectrum = _read_json(run / "tbtrans_te" / "spectrum.json")
        kgrid = spectrum.get("kgrid") if isinstance(spectrum, dict) else None
        spec = _read_json(run / "run_spec.json") or {}
        cfg = spec.get("config", {})
        settings = dict(cfg.get("siesta", {}))
        for key in ("contact", "electrode_reuse", "reuse_relax_from", "reuse_scf_from", "fixed_geometry_from"):
            settings.pop(key, None)
        protocol = {"spin": results.get("spin"),
                    "temperature_K": results.get("temperature_K"),
                    "molecule": spec.get("molecule", {}).get("sha256"),
                    "anchors": [cfg.get("electrode", {}).get(side + "_anchor")
                                for side in ("left", "right")],
                    "settings": settings,
                    "window": cfg.get("transport", {}).get("energy_window"),
                    "smearing_eV": results.get("smearing_eV"),
                    "tbtrans_kgrid": list(kgrid) if isinstance(kgrid, (list, tuple)) else kgrid}
        record["upstream_sha256"] = results.get("upstream_sha256")
        record["protocol"] = protocol
        if (protocol["molecule"] and protocol["settings"] and protocol["tbtrans_kgrid"]
                and all(protocol[key] is not None for key in ("spin", "temperature_K", "smearing_eV"))):
            record["protocol"]["digest"] = _digest(protocol)
        else:
            record["protocol"] = None
            record["missing"].append("protocol")
    else:
        record["missing"].append("junction_analyze/results.json")

    has_intended = any(record["intended"].values())
    has_achieved = any(record["achieved"].values())
    has_gates = bool(record["gates"])
    if has_intended and has_achieved and has_gates:
        record["status"] = "ok"
    elif has_intended or has_achieved or has_gates:
        record["status"] = "partial"
    return record


def _motif_label(record: dict) -> str:
    left = (record["intended"].get("left") or {}).get("motif")
    right = (record["intended"].get("right") or {}).get("motif")
    if left and right and left != right:
        return "%s / %s" % (left, right)
    return str(left or right or "?")


def _migrated(record: dict) -> bool:
    return any(bool((entry or {}).get("migrated"))
               for entry in (record["achieved"] or {}).values())


def compare_runs(records: list[dict]) -> dict:
    """逐 run 对照；协议不一致与位点迁移的行不参与分组统计。"""
    if not records:
        raise ScanError("没有可对照的 run")
    digests = [record["protocol"]["digest"] for record in records
               if isinstance(record.get("protocol"), dict)]
    majority = None
    if digests:
        counts: dict[str, int] = {}
        for digest in digests:
            counts[digest] = counts.get(digest, 0) + 1
        best = max(counts.values())
        leaders = [key for key, n in counts.items() if n == best]
        if len(leaders) == 1:
            majority = leaders[0]
    rows = []
    for record in records:
        digest = (record.get("protocol") or {}).get("digest")
        # 没有采集到电导的 run（status=partial/missing）本来就没有协议信息，
        # 不能当成"协议不一致"——那会让缺结果的变体看起来像参数被改过。
        protocol_differs = (digest is not None
                            and digest != majority)
        migrated = _migrated(record)
        gates = record.get("gates") or {}
        value = gates.get("G_over_G0")
        eligible = (record["status"] == "ok" and isinstance(value, (int, float))
                    and math.isfinite(value) and record.get("relax_passed") is True
                    and digest is not None and not migrated and not protocol_differs)
        left = record["intended"].get("left") or {}
        right = record["intended"].get("right") or {}
        rows.append({
            "run": record["run"], "run_dir": record["run_dir"],
            "status": record["status"],
            "motif": _motif_label(record),
            "motifs": {"left": left.get("motif"), "right": right.get("motif")},
            "intended_site": {"left": left.get("site"), "right": right.get("site")},
            "height_A": {"left": left.get("height_A"), "right": right.get("height_A")},
            "final_site": {side: (record["achieved"].get(side) or {}).get("final_site")
                           for side in ("left", "right")},
            "migrated": migrated,
            "protocol_differs": protocol_differs,
            "protocol_digest": digest,
            "G_over_G0": value,
            "G_S": gates.get("G_S"),
            "fermi_eV": gates.get("fermi_eV"),
            "physical_verdict": gates.get("physical_verdict"),
            "relax_passed": record.get("relax_passed"),
            "issues": record.get("issues") or [],
            "warnings": record.get("warnings") or [],
            "missing": record.get("missing") or [],
            "eligible": eligible,
        })
    stats: dict[str, dict] = {}
    for row in rows:
        if not row["eligible"]:
            continue
        bucket = stats.setdefault(row["motif"], {"count": 0, "values": []})
        bucket["values"].append(float(row["G_over_G0"]))
    summary = {}
    for motif, bucket in stats.items():
        values = bucket["values"]
        summary[motif] = {"count": len(values), "median": statistics.median(values),
                          "min": min(values), "max": max(values)}
    return {
        "schema": SCHEMA,
        "rows": rows,
        "groups": summary,
        "protocol": {"digest": majority,
                     "count": len(set(digests)),
                     "runs": len(digests),
                     "consistent": len(set(digests)) <= 1},
        "tolerance": DEFAULT_TOL,
        "scope": ("只读对照：不判最优接触，不改 physics_verdict；"
                  "migrated/协议不一致的行不参与分组统计"),
    }


def _fmt(value: object, spec: str) -> str:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return "—" if value is None else str(value)
    return spec % value


def render_compare(result: dict) -> str:
    """Markdown 对照表：intended vs achieved + G/G0 + 协议标记。"""
    rows = result["rows"]
    lines = ["# 接触构型对照", ""]
    protocol = result["protocol"]
    total = len(rows)
    known = protocol.get("runs", total)
    if protocol["consistent"]:
        if not known:
            lines.append("所有 run 都没有协议信息（尚未采集电导），无法比对协议。")
        else:
            extra = ("" if known == total
                     else "；另有 %d 个 run 尚未采集电导，没有协议信息" % (total - known))
            lines.append("协议指纹一致（digest %s，%d 个 run 有协议信息）：自旋/展宽/"
                         "温度/分子/基组与网格设置相同%s。"
                         % (protocol["digest"], known, extra))
    else:
        lines.append("协议指纹**不一致**（%d 种）：标有 `protocol-differs` 的行只报数，"
                     "不参与分组统计。" % protocol["count"])
    lines.append("")
    if known and not protocol["digest"]:
        lines.append("协议组数量并列，未选出主组，不汇总跨组数据。")
    header = ["run", "协议", "motif", "高度 Å", "intended site", "final site (L/R)",
              "migrated", "G/G0", "E_F eV", "状态"]
    lines.append("| " + " | ".join(header) + " |")
    lines.append("| " + " | ".join("---" for _ in header) + " |")
    for row in rows:
        heights = [row["height_A"].get(side) for side in ("left", "right")]
        if heights[0] is not None and heights[0] == heights[1]:
            height = _fmt(heights[0], "%.2f")
        else:
            height = "/".join(_fmt(value, "%.2f") for value in heights)
        sites = "/".join(str(row["intended_site"].get(side) or "—")
                         for side in ("left", "right"))
        final = "/".join(str(row["final_site"].get(side) or "—")
                         for side in ("left", "right"))
        flags = []
        if row["migrated"]:
            flags.append("**位点迁移**")
        if row["protocol_differs"]:
            flags.append("`protocol-differs`")
        status = row["status"]
        if flags:
            status += " · " + " · ".join(flags)
        cells = [row["run"], (row["protocol_digest"] or "—")[:10], row["motif"], height, sites, final,
                 "是" if row["migrated"] else "否",
                 _fmt(row["G_over_G0"], "%.6g"), _fmt(row["fermi_eV"], "%.4f"), status]
        lines.append("| " + " | ".join(cells) + " |")
    if any(row["migrated"] for row in rows):
        lines.append("")
        lines.append("位点迁移 = 弛豫后锚点的 registration 或邻位集合变了；"
                     "该 run 的数值不能当作 intended motif 的证据。")
    if result["groups"]:
        lines.append("")
        lines.append("## 按 motif 分组（仅 migrated=false 且协议一致）")
        lines.append("")
        lines.append("| motif | run 数 | G/G0 中位数 | 最小 | 最大 |")
        lines.append("| --- | --- | --- | --- | --- |")
        for motif, bucket in sorted(result["groups"].items()):
            lines.append("| %s | %d | %.6g | %.6g | %.6g |"
                         % (motif, bucket["count"], bucket["median"],
                            bucket["min"], bucket["max"]))
    lines.append("")
    lines.append(result["scope"])
    return "\n".join(lines)


def gather(paths: list[Path]) -> list[dict]:
    """从 scan.json 或 run 目录收集记录（scan.json 展开为各变体 run_dir）。"""
    records: list[dict] = []
    for item in paths:
        path = Path(item)
        if path.is_file():
            manifest = load_manifest(path)
            for variant in manifest["variants"]:
                records.append(collect_run(run_dir_for(variant)))
            continue
        if not path.is_dir():
            raise ScanError("%s 既不是 run 目录也不是 scan.json" % path)
        if (path / "electrode_build/electrode_metadata.json").is_file() and not (path / "siesta_junction_relax").is_dir():
            raise ScanError(f"{path} 是有限簇运行目录，请使用 contacts compare --records-only 核对双侧接触")
        if not ((path / "junction_analyze" / "results.json").is_file()
                or (path / "siesta_junction_relax" / "contacts.json").is_file()):
            raise ScanError("%s 里没有 junction_analyze/results.json 或 "
                            "siesta_junction_relax/contacts.json" % path)
        records.append(collect_run(path))
    return records
