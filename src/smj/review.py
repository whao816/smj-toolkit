"""结构 / 结果复核门（review）：连接核对、可接受偏差与 review.json。

复核分两层，**不混在一起**：

1. **结构几何** —— 有 ``electrode_build/geometry.in`` 时调 vendored
   ``validate_junction_geometry``（表面索引/输运轴/接触重叠/Au-S 锚定），
   error 级问题直接阻断；
2. **连接核对（connection check；2026-11-15 前叫 A2 人工确认）** —— 读
   ``electrode_build/connection_check.json``（旧 run 读 ``a2_confirmation.json``，
   vendored ``fingerprint.record_confirmation`` 的格式）与当前几何指纹：

   - ``ReviewConfig.connection_check=True`` 且**无核对记录** -> ``blocked``；
   - 确认有效（指纹一致）-> 通过；
   - 指纹失效（几何已变）-> 用记录里的表面原子坐标与当前 ``geometry.in``
     比较**最大位移**（Å）：没有可比坐标（旧记录/几何缺失）一律 ``blocked``，
     不拿"没量化"当通过；只有显式给 ``accept_deviation`` 且位移在阈值内，
     才记 ``warning`` + ``accepted=True``（报告须标注人工豁免）。
   - ``connection_check=False`` 时连接核对只是加分证据：缺失/失效记 info/warning，
     不阻断（但结构几何 error 仍然阻断）。

``ReviewConfig.auto_connection_check``（默认 True）让 ``smj review`` 在复核前
自动登记核对记录（审计通过才签；出图不可用时退化为只记指纹），
``runner`` 也在 electrode_build 采集后自动登记，所以默认路径不需要手工签署。

``review.json`` 是派生结果，默认覆盖（``force=False`` 才跳过）；与
``report.py`` 不覆盖外部 run 文件的策略不同，原因写在函数 docstring。

vendored 模块全部 lazy import。
"""

from __future__ import annotations

import json
import math
import os
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

from .config import ReviewConfig
from .provenance import (
    PROTOCOL_SCHEMA,
    compare_protocol_configs,
    load_run_spec,
    protocol_components,
    protocol_sha256,
    sha256_file,
)
from .errors import SmjError
from .spin_partition import molecular_evidence_text, off_molecule_share, read_partition
from .spin_summary import (findings as spin_findings, normalize as normalize_spin,
                           recorded_bs_constraint)
from .state import RunLayout, normalize_stage, now_iso

REVIEW_SCHEMA = "smj.review.v1"

#: 连接核对相关文件（与 vendored fingerprint/a2_viz 同名；2026-11-15 更名）。
CONFIRM_FILE = "connection_check.json"
AUDIT_FILE = "connection_check_audit.json"
#: 更名前的兼容名（旧 run 目录只读）：先「表面核对」时代，再更早的 A2 时代。
LEGACY_CONFIRM_FILES = ("surface_check.json", "a2_confirmation.json")
LEGACY_AUDIT_FILES = ("surface_check_audit.json", "a2_surface_audit.json")
LEGACY_CONFIRM_FILE = LEGACY_CONFIRM_FILES[-1]
LEGACY_AUDIT_FILE = LEGACY_AUDIT_FILES[-1]
METADATA_FILE = "electrode_metadata.json"
GEOMETRY_FILE = "geometry.in"

SIDES = ("left", "right")


def _first_existing(directory: Path, names: tuple[str, ...]) -> Path | None:
    for name in names:
        candidate = directory / name
        if candidate.is_file():
            return candidate
    return None


# --------------------------------------------------------------------------- #
# 结果对象
# --------------------------------------------------------------------------- #
@dataclass
class ReviewResult(Mapping):
    status: str = "passed"
    issues: list[dict] = field(default_factory=list)
    connection_check: dict | None = None
    structure: dict | None = None
    spin: dict | None = None
    thermal: dict | None = None
    run_id: str | None = None
    accepted: bool = False
    review_path: str | None = None
    written: bool = False
    siesta: dict | None = None

    @property
    def ok(self) -> bool:
        """``blocked`` 才是不通过；warning/info 不阻断。"""
        return self.status != "blocked"

    @property
    def errors(self) -> int:
        return sum(1 for i in self.issues if i["severity"] == "error")

    @property
    def warnings(self) -> int:
        return sum(1 for i in self.issues if i["severity"] == "warning")

    def add(self, severity: str, code: str, message: str, **extra: Any) -> dict:
        if severity not in ("error", "warning", "info"):
            raise ValueError("非法 severity %r" % (severity,))
        issue = {"severity": severity, "code": code, "message": message}
        issue.update({k: v for k, v in extra.items() if v is not None})
        self.issues.append(issue)
        return issue

    def codes(self) -> list[str]:
        return [i.get("code", "") for i in self.issues]

    def finalize(self) -> "ReviewResult":
        """汇总状态：error 必阻断；结构几何的**方向性告警**只记录、不降级。

        连接核对门的 warning（缺记录但未要求、显式接受偏差、审计异常）才把整体
        状态降为 ``warning``；``geometry_missing`` 这类"复核无法执行"也算 warning。
        开壳层的 ``open_shell_uncalibrated``/``spin_channels_missing`` 同样降为
        ``warning``（判据族对该体系未校准，结论可信度必须显示出来），但不阻断。
        """
        if any(i["severity"] == "error" for i in self.issues):
            self.status = "blocked"
            return self
        gate_warning = any(
            i["severity"] == "warning" and (
                str(i.get("code", "")).startswith("connection_check_")
                or str(i.get("code", "")).startswith("a2_")
                or str(i.get("code", "")).startswith("provenance_")
                or str(i.get("code", "")).startswith("ph_")
                or str(i.get("code", "")).startswith("thermal_")
                or str(i.get("code", "")).startswith("siesta_")
                or i.get("code") in ("geometry_missing", "geometry_metadata_missing",
                                     "geometry_metadata_unreadable", "geometry_check_failed",
                                     "open_shell_uncalibrated", "spin_channels_missing"))
            for i in self.issues)
        self.status = "warning" if gate_warning else "passed"
        return self

    def to_dict(self, config: ReviewConfig | None = None) -> dict:
        if config is None:
            config = getattr(self, "config_used", None)
        return {
            "schema": REVIEW_SCHEMA,
            "generated_at": now_iso(),
            "run_id": self.run_id,
            "status": self.status,
            "ok": self.ok,
            "accepted": self.accepted,
            "config": {
                "connection_check": getattr(config, "connection_check", None),
                "connection_check_deviation": getattr(config, "connection_check_deviation", None),
                "auto_connection_check": getattr(config, "auto_connection_check", None),
                "accept_deviation": getattr(config, "accept_deviation", None),
            },
            "issues": list(self.issues),
            "errors": self.errors,
            "warnings": self.warnings,
            "connection_check": self.connection_check,
            "structure": self.structure,
            "spin": self.spin,
            "thermal": self.thermal,
            **({"backend": "transiesta", "siesta": self.siesta,
                "physics_verdict": self.siesta["physics_verdict"]} if self.siesta is not None else {}),
            "review_path": self.review_path,
            "written": self.written,
        }

    # -- dict 式访问 -------------------------------------------------------- #
    def __getitem__(self, key: str) -> Any:
        return self.to_dict()[key]

    def get(self, key: str, default: Any = None) -> Any:
        return self.to_dict().get(key, default)

    def __iter__(self):
        return iter(self.to_dict())

    def __len__(self) -> int:
        return len(self.to_dict())


# --------------------------------------------------------------------------- #
# 工具
# --------------------------------------------------------------------------- #
def _write_json(payload: Mapping[str, Any], path: str | Path) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(target.name + ".tmp")
    tmp.write_text(json.dumps(dict(payload), indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8", newline="\n")
    os.replace(tmp, target)
    return target


def _run_dir_of(target: Any) -> tuple[Path, Any]:
    if hasattr(target, "run_dir") and not isinstance(target, (str, Path)):
        return Path(target.run_dir), target
    return Path(target), None


def _has_confirmation(path: Path) -> bool:
    """该目录是否有连接核对记录（新名或更名前的旧名）。"""
    return _first_existing(path, (CONFIRM_FILE,) + LEGACY_CONFIRM_FILES) is not None


def find_build_dir(run_dir: str | Path) -> Path | None:
    """定位连接核对的对象：``electrode_build``（旧名 ``au60_build`` / ``auN_build``）。

    2026-11-13 起 ``au_relax`` 已从主链路移除，核对的对象就是贴装后的建结几何；
    旧 run（只有 ``au_relax`` 而没有 build 目录）作为兼容回退。
    """
    root = Path(run_dir)
    if not root.is_dir():
        return None
    preferred = RunLayout(root).stage_dir("electrode_build")
    legacy = root / "au_relax"
    if preferred.is_dir():
        # 旧 run 的核对记录签在 au_relax 几何上；若新口径的 electrode_build 还没有记录，
        # 仍以旧对象为准，避免显式兼容旧 run 时误报 connection_check_missing。
        if _has_confirmation(legacy) and not _has_confirmation(preferred):
            return legacy
        return preferred
    for child in sorted(root.iterdir()):
        if child.is_dir() and child.name.startswith("au") and child.name.endswith("_build"):
            return child
    if (legacy / GEOMETRY_FILE).is_file() and (legacy / METADATA_FILE).is_file():
        return legacy
    return None


def _indices(data: Mapping[str, Any] | None) -> dict[str, list[int]] | None:
    """从 confirmation/metadata 里取左右表面索引（兼容 indices 嵌套）。"""
    if not isinstance(data, Mapping):
        return None
    payload = data.get("indices") if isinstance(data.get("indices"), Mapping) else data
    surface = payload.get("surface_indices") if isinstance(
        payload.get("surface_indices"), Mapping) else payload
    out: dict[str, list[int]] = {}
    for side in SIDES:
        values = surface.get("%s_surface_indices" % side)
        if values is None:
            values = data.get("%s_surface_indices" % side)
        if values:
            try:
                out[side] = [int(v) for v in values]
            except (TypeError, ValueError):
                return None
    return out if len(out) == 2 else None


def surface_index_deviation(recorded: Mapping[str, Any] | None,
                            current: Mapping[str, Any] | None) -> float | None:
    """表面索引偏差：``1 - 交集 / 较大集合``（0=完全一致，1=完全换了一套原子）。

    两侧分别算后按基数加权汇总；任一侧缺索引 -> ``None``（无法量化，不臆断）。
    """
    rec = _indices(recorded)
    cur = _indices(current)
    if not rec or not cur:
        return None
    overlap = 0
    denom = 0
    for side in SIDES:
        a, b = set(rec[side]), set(cur[side])
        overlap += len(a & b)
        denom += max(len(a), len(b))
    return (1.0 - float(overlap) / denom) if denom else None


def surface_coord_deviation(recorded: Mapping[str, Any] | None,
                            build_dir: Path | None) -> float | None:
    """记录时表面原子与当前 ``geometry.in`` 的最大欧氏位移（Å）。

    指纹只能回答"字节是否相同"，回答不了"坐标挪了多少"。这里用记录随存的
    ``surface_coords``（1-based 索引）量化位移；缺坐标、几何不可读、索引越界
    或元素对不上都返回 ``None``——调用方必须按"无法确认"处理，而不是猜 0。
    """
    if not isinstance(recorded, Mapping) or build_dir is None:
        return None
    coords = recorded.get("surface_coords")
    if not isinstance(coords, Mapping) or not coords:
        return None
    geometry = Path(build_dir) / GEOMETRY_FILE
    if not geometry.is_file():
        return None
    try:
        from .junction.geometry import read_aims_geometry
        atoms = read_aims_geometry(geometry)
    except (OSError, ValueError):
        return None
    worst = 0.0
    seen = 0
    for side in SIDES:
        rows = coords.get(side)
        if not isinstance(rows, list):
            continue
        for row in rows:
            try:
                idx, element, x, y, z = row
                idx = int(idx)
                x, y, z = float(x), float(y), float(z)
            except (TypeError, ValueError):
                return None
            if not (1 <= idx <= len(atoms)):
                return None
            atom = atoms[idx - 1]
            if atom.element != element:
                return None
            worst = max(worst, math.dist(atom.coord(), (x, y, z)))
            seen += 1
    return worst if seen else None


def _load_json(path: Path) -> tuple[dict | None, str | None]:
    if not path.is_file():
        return None, None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return None, str(exc)
    return (payload if isinstance(payload, dict) else None), None


def _structure_checkpoint_issues(result: ReviewResult, run_dir: Path) -> None:
    """消费 junction.review 的结构检查点（2026-11-22 复审 P2）。

    该模块此前**全仓无 import**：引擎不写 review xyz，review 也不读记录，
    "两处人工检查点"只是文档里的承诺。现在两条边都接上：

    * 阶段 prepare 时写 ``review_tips.xyz`` / ``review_junction.xyz``；
    * 本函数对已存在的检查点核对 ``structure_review.json`` 的记录。

    未签署**不是**错误（独立包本来就不提供签署命令），记 info 提示"已写出、
    等人看"；只有"签过但对不上当前几何"才记 warning（结构被改过/阶段重跑）。
    system 一律用 None：xyz 注释行参与字节指纹，写与查必须同源；用配置名
    会在无 smj.yaml 的独立 run 上写出与复核不一致的注释，把同一几何判失效。
    """
    try:
        from smj.junction import review as checkpoint
    except Exception as exc:  # noqa: BLE001 —— 内核缺失不应让整份 review 崩
        result.add("info", "structure_checkpoint_unavailable",
                   "junction.review 不可用，检查点复核跳过: %s" % exc)
        return
    try:
        stages = checkpoint.discover_review_stages(run_dir)
    except OSError as exc:
        result.add("warning", "structure_checkpoint_failed",
                   "列结构检查点失败: %s" % exc)
        return
    for stage in stages:
        key = checkpoint.review_key(stage)
        stage_dir = Path(run_dir) / stage
        xyz = checkpoint.xyz_path(stage_dir, key)
        if not xyz.is_file():
            result.add("info", "structure_check_pending",
                       "检查点 %s 尚未写出 %s（阶段 prepare 未完成？）"
                       % (stage, checkpoint.REVIEW_XYZ[key]))
            continue
        chk = checkpoint.check_confirmation(stage_dir, key, system=None)
        if chk.get("valid"):
            result.add("info", "structure_checkpoint_confirmed",
                       "检查点 %s 已人工确认（%s @ %s）"
                       % (stage, chk.get("who") or "?", chk.get("when") or "?"),
                       value=chk.get("fingerprint") or chk.get("current"))
        elif chk.get("present"):
            result.add("warning", "structure_check_stale",
                       "检查点 %s 的确认记录已失效: %s"
                       % (stage, chk.get("reason") or "指纹不符"))
        else:
            result.add("info", "structure_check_unconfirmed",
                       "检查点 %s 已写出 %s，等待人工检查（本包不提供签署命令；"
                       "确认与否不影响机械判据）" % (stage, xyz.name))


# --------------------------------------------------------------------------- #
# 结构几何
# --------------------------------------------------------------------------- #
def _structure_review(result: ReviewResult, build_dir: Path | None,
                      geometry: str | Path | None = None,
                      metadata: Mapping[str, Any] | None = None,
                      require_two_sides: bool = False) -> None:
    if build_dir is None:
        result.add("warning", "geometry_missing",
                   "无 electrode_build 阶段目录，结构几何复核跳过（阶段未 prepare？）")
        return
    geo_path = Path(geometry) if geometry else build_dir / GEOMETRY_FILE
    if not geo_path.is_file():
        result.add("warning", "geometry_missing",
                   "无建结几何 %s，结构几何复核跳过" % geo_path)
        return
    meta = metadata
    if meta is None:
        meta, error = _load_json(build_dir / METADATA_FILE)
        if error:
            result.add("error", "geometry_metadata_unreadable",
                       "%s 不可解析: %s" % (METADATA_FILE, error))
            return
    if not meta:
        result.add("error", "geometry_metadata_missing",
                   "缺 %s：无法校验表面索引/输运轴" % METADATA_FILE)
        return
    try:
        from smj.junction.validate import validate_junction_geometry  # lazy: vendored
        verdict = validate_junction_geometry(build_dir, metadata=dict(meta),
                                             geometry=geo_path)
    except Exception as exc:  # noqa: BLE001
        result.add("error", "geometry_check_failed", "结构几何检查失败: %s" % exc)
        return
    checks = []
    for check in verdict.get("checks", []):
        # 连接核对由本模块单独复核（避免同一事实两条结论）。
        if check.get("name") in ("junction_connection_check", "junction_surface_check",
                                 "junction_a2_confirmation"):
            continue
        checks.append(check)
        if check.get("passed"):
            continue
        severity = {"error": "error", "warn": "warning"}.get(check.get("severity"), "info")
        result.add(severity, "structure:%s" % check.get("name", "unknown"),
                   str(check.get("detail", "")), value=check.get("value"))
    result.structure = {
        "passed": verdict.get("passed"),
        "errors": verdict.get("errors"),
        "warnings": verdict.get("warnings"),
        "geometry": str(geo_path),
        "metadata": str(build_dir / METADATA_FILE) if meta else None,
        "checks": checks,
    }
    if verdict.get("passed") and not verdict.get("warnings"):
        result.add("info", "structure_ok", "结构几何闸门通过")
    _anchor_report(result, geo_path, meta, require_two_sides=require_two_sides)


def _anchor_report(result: ReviewResult, geo_path: Path,
                   meta: Mapping[str, Any],
                   require_two_sides: bool = False) -> None:
    """锚定接触几何（M–X 距离 / C–X–M 角）——只报告，不判定。

    ``validate_junction_geometry`` 已核 Au–S 锚定是否在带内；这里补的是**角度**：
    S 若接近线形（~180°）通常意味着过度拉伸/插进金属，C–S–M 明显小于 90° 则可能
    被相邻原子挤压。合格区间取决于锚定化学与表面位点，所以只写 ``info`` + JSON。
    """
    try:
        from smj.junction.geometry import read_aims_geometry  # lazy: vendored

        from smj.checks import anchor_contacts

        atoms = read_aims_geometry(geo_path)
    except Exception:  # noexcept: 几何不可解析时 validate 已经报过
        return
    metal = "Au"
    for key in ("electrode", "electrode_element", "metal"):
        value = meta.get(key) if isinstance(meta, Mapping) else None
        if isinstance(value, str) and value:
            metal = value
        elif isinstance(value, Mapping) and value.get("element"):
            metal = str(value["element"])
    contacts = anchor_contacts(atoms, metal_element=metal)
    result.structure["anchors"] = contacts
    _same_side_report(result, atoms, meta)
    _electrode_sides_report(result, atoms, meta, require_two_sides=require_two_sides)
    if not contacts:
        result.add("info", "structure:anchor_contacts",
                   "未找到贴着 %s 的锚定原子（S/N/Se）：接触几何无法报告" % metal)
        return
    parts = []
    for item in contacts:
        text = "%s%d–%s%d %.2f Å" % (
            item["anchor_element"], item["anchor"], item["metal_element"],
            item["metal"], item["metal_distance_A"])
        if item["angle_deg"] is not None:
            text += "，%s%d–%s%d–%s%d %.1f°" % (
                item["neighbor_element"], item["neighbor"], item["anchor_element"],
                item["anchor"], item["metal_element"], item["metal"], item["angle_deg"])
        parts.append(text)
    result.add("info", "structure:anchor_contacts",
               "锚定接触：%s（只报告；合格区间取决于锚定化学与位点）" % "；".join(parts))


def _same_side_report(result: ReviewResult, atoms, meta: Mapping[str, Any]) -> None:
    """两侧电极的锚–金属键是否同向（接触几何事实，只告警；2026-12-10 用户 m01246）。

    与 ``aims_tip_relax.collect`` 的 ``contact_sides`` 同口径：锚->tip 单位向量
    夹角 < 60° 记为同侧、> 120° 记为异侧，中间区间不判。缺 tip/linker 索引的旧
    metadata 直接跳过（不报错）。
    """
    try:
        left_tip = int(meta["left_tip_index"]) - 1
        right_tip = int(meta["right_tip_index"]) - 1
        left_link = int(meta["left_linker_index"]) - 1
        right_link = int(meta["right_linker_index"]) - 1
    except (KeyError, TypeError, ValueError):
        return
    try:
        from smj.junction.geometry import dot, sub, unit

        dirs = [unit(sub(atoms[tip].coord(), atoms[link].coord()))
                for tip, link in ((left_tip, left_link), (right_tip, right_link))]
    except (IndexError, ValueError, ZeroDivisionError):
        return
    cos = max(-1.0, min(1.0, dot(dirs[0], dirs[1])))
    angle = math.degrees(math.acos(cos))
    if cos > 0.5:
        result.add(
            "warning", "contact_same_side",
            "两侧电极的锚->金属键同向（夹角 %.1f°）：两个半无限电极位于分子同一侧，"
            "不是左右夹心几何（接触几何事实，只告警、不改机械判据）" % angle)
    elif cos < -0.5:
        result.add(
            "info", "contact_two_sides",
            "两侧电极的锚->金属键反向（夹角 %.1f°）：电极分居分子两侧" % angle)
    else:
        result.add(
            "info", "contact_sides_unclear",
            "两侧电极的锚->金属键夹角 %.1f°：同侧/异侧无法判定" % angle)


def _electrode_sides_report(result: ReviewResult, atoms, meta: Mapping[str, Any],
                            require_two_sides: bool = False) -> None:
    """两侧电极团簇是否分居分子两侧（器件几何事实；2026-12-11）。

    与 ``_same_side_report`` 互补：那里看的是锚->tip 键方向（分子-接触层面），
    这里看的是**电极团簇质心**相对分子质心的方位（器件层面）。两个半无限电极
    从同一侧接触分子时，几何上不是标准 facing-lead 两探针，G/S 不能与两侧结
    直接比较——旧流程只按 tip 方向装电极、没有这层检查，所以同侧结会静默通过。

    判据：比较两侧团簇质心相对分子质心的 z 位移（器件 cell 输运轴 z）；同号
    记同侧、异号记异侧，|Δz| < 1 Å 不判。不用两质心方向的夹角：两个团簇横向
    错开时夹角会虚大（m0-syn 实测 79.4°），把同侧误判成 unclear。

    ``review.require_two_sides=true`` 时同侧/判不出都记 ``error``（review blocked，
    报告工程判定失败）；默认只告警/记录，不改机械判据。
    """
    try:
        original = int(meta["original_atom_count"])
        left_tip = int(meta["left_tip_index"]) - 1
        right_tip = int(meta["right_tip_index"]) - 1
        left_idx = [int(i) - 1 for i in meta["left_electrode_indices"]]
        right_idx = [int(i) - 1 for i in meta["right_electrode_indices"]]
    except (KeyError, TypeError, ValueError):
        if require_two_sides:
            result.add(
                "error", "electrode_sides_unclear",
                "无法判定电极侧：metadata 缺电极索引（旧 run 或建结失败）；"
                "review.require_two_sides=true 要求确认电极分居分子两侧")
        return
    molecule = [i for i in range(original) if i not in (left_tip, right_tip)]
    if (not molecule or not left_idx or not right_idx
            or max(molecule + left_idx + right_idx) >= len(atoms)):
        if require_two_sides:
            result.add(
                "error", "electrode_sides_unclear",
                "无法判定电极侧：电极/分子原子索引不可用；"
                "review.require_two_sides=true 要求确认电极分居分子两侧")
        return
    try:
        def centroid(indices):
            coords = [atoms[i].coord() for i in indices]
            n = float(len(coords))
            return (sum(c[0] for c in coords) / n,
                    sum(c[1] for c in coords) / n,
                    sum(c[2] for c in coords) / n)

        c_mol = centroid(molecule)
        c_left = centroid(left_idx)
        c_right = centroid(right_idx)
    except (IndexError, ValueError, ZeroDivisionError):
        if require_two_sides:
            result.add(
                "error", "electrode_sides_unclear",
                "无法判定电极侧：坐标读取失败；review.require_two_sides=true "
                "要求确认电极分居分子两侧")
        return
    # 电极团簇在器件 cell 里沿 z 两侧延伸（输运轴 z）；按质心的 z 位移判方位。
    # 不能用两质心方向的夹角：两个团簇横向错开（分子长轴沿 x）时夹角会虚大，
    # 把"同侧"误判成 79°（m0-syn 实测），所以只看 z 符号。
    dz_left = c_left[2] - c_mol[2]
    dz_right = c_right[2] - c_mol[2]
    note = "；review.require_two_sides=true 要求电极分居分子两侧" if require_two_sides else ""
    if abs(dz_left) < 1.0 or abs(dz_right) < 1.0:
        result.add(
            "error" if require_two_sides else "info", "electrode_sides_unclear",
            "两侧电极团簇相对分子质心的 z 位移不足（%+.2f / %+.2f Å）："
            "同侧/异侧无法判定%s" % (dz_left, dz_right, note))
        return
    if dz_left * dz_right > 0:
        result.add(
            "error" if require_two_sides else "warning", "electrode_same_side",
            "两个电极团簇都在分子同一侧（z 位移 %+.1f / %+.1f Å）：共面/侧接触器件，"
            "不是标准 facing-lead 两探针；G/S 不能与两侧结的数值直接比较%s"
            % (dz_left, dz_right, note))
    else:
        result.add(
            "info", "electrode_two_sides",
            "两个电极团簇分居分子两侧（z 位移 %+.1f / %+.1f Å）：标准 facing-lead "
            "两探针几何" % (dz_left, dz_right))


# --------------------------------------------------------------------------- #
# 连接核对（connection check；2026-11-15 前叫 A2 人工确认）
# --------------------------------------------------------------------------- #
def _connection_check_state(build_dir: Path | None) -> dict:
    state: dict[str, Any] = {"present": False, "valid": False, "confirmation": None,
                             "audit": None, "recorded": None, "current": None,
                             "deviation": None, "reason": None}
    if build_dir is None:
        state["reason"] = "无 electrode_build 阶段目录"
        return state
    confirm_path = _first_existing(build_dir, (CONFIRM_FILE,) + LEGACY_CONFIRM_FILES)
    if confirm_path is None:
        confirm_path = build_dir / CONFIRM_FILE
    audit_path = _first_existing(build_dir, (AUDIT_FILE,) + LEGACY_AUDIT_FILES)
    if audit_path is None:
        audit_path = build_dir / AUDIT_FILE
    metadata, _meta_error = _load_json(build_dir / METADATA_FILE)
    state["current_indices"] = _indices(metadata) if metadata else None
    if audit_path.is_file():
        audit = None
        try:
            audit = json.loads(audit_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            audit = None
        state["audit"] = {"path": str(audit_path),
                          "ok": bool((audit or {}).get("ok")),
                          "checks": (audit or {}).get("checks")}
    if not confirm_path.is_file():
        state["reason"] = "尚无连接核对记录（%s）" % confirm_path
        return state
    state["present"] = True
    confirmation, error = _load_json(confirm_path)
    state["confirmation"] = str(confirm_path)
    if error or confirmation is None:
        state["reason"] = "连接核对记录不可解析: %s" % (error or "非对象")
        return state
    state["recorded"] = {key: confirmation.get(key) for key in
                         ("fingerprint", "who", "when", "indices")}
    state["recorded_indices"] = _indices(confirmation)
    state["deviation"] = surface_index_deviation(confirmation, metadata)
    state["deviation_geom_A"] = surface_coord_deviation(confirmation, build_dir)
    try:
        from smj.junction.fingerprint import check_confirmation  # lazy: vendored
        checked = check_confirmation(build_dir)
    except Exception as exc:  # noqa: BLE001
        state["reason"] = "连接核对指纹检查失败: %s" % exc
        return state
    state["valid"] = bool(checked.get("valid"))
    state["present"] = bool(checked.get("present"))
    state["fingerprint_current"] = checked.get("current")
    state["fingerprint_recorded"] = checked.get("recorded")
    state["reason"] = checked.get("reason")
    return state


def _auto_connection_check(result: ReviewResult, run_dir: Path,
                        build_dir: Path | None, config: ReviewConfig,
                        *, force: bool = False) -> None:
    """默认自动登记连接核对（``ReviewConfig.auto_connection_check``）。

    审计通过才签；无 matplotlib 时退化为"只记指纹不出图"（图只是证据留存，
    自动模式本来就没有人工看图这一步）。拒绝时只记 warning —— 若闸门开着，
    随后的 connection-check 复核会把它升级为 error，保持 fail-closed。
    """
    if build_dir is None:
        return
    current = _connection_check_state(build_dir)
    if current["valid"] and not force:
        return
    try:
        from .a2 import approve_connection_check
    except Exception as exc:  # noqa: BLE001
        result.add("warning", "connection_check_auto_failed",
                   "自动连接核对不可用: %s" % exc)
        return
    try:
        approval = approve_connection_check(run_dir, who="auto", stage=build_dir,
                                         force=force)
        if not approval.ok and approval.code == "figure_failed":
            approval = approve_connection_check(run_dir, who="auto", stage=build_dir,
                                             no_figure=True, force=force)
    except Exception as exc:  # noqa: BLE001
        result.add("warning", "connection_check_auto_failed",
                   "自动连接核对失败: %s" % exc)
        return
    if approval.ok:
        result.add("info", "connection_check_auto_signed",
                   "已自动登记连接核对（指纹 %s）"
                   % str(approval.fingerprint or "")[:12])
    else:
        result.add("warning", "connection_check_auto_refused",
                   "自动连接核对未登记（%s）：%s" % (approval.code, approval.reason),
                   code_detail=approval.code)


def _connection_check_review(result: ReviewResult, build_dir: Path | None,
                          config: ReviewConfig) -> None:
    check = _connection_check_state(build_dir)
    result.connection_check = check
    if not check["present"]:
        if config.connection_check:
            result.add("error", "connection_check_missing",
                       "报错：缺连接核对记录（%s）；connection_check=true 要求先核对表面原子"
                       "（默认自动登记，可重跑 review 或设 review.auto_connection_check: true）"
                       % CONFIRM_FILE)
        else:
            result.add("info", "connection_check_disabled",
                       "连接核对未作为闸门（review.connection_check=false）；%s"
                       % (check.get("reason") or "无核对记录"))
        return
    if check.get("audit") and not check["audit"]["ok"]:
        severity = "error" if config.connection_check else "warning"
        result.add(severity, "connection_check_audit_failed",
                   "表面审计未通过（%s）：表面三元组/与 tcontrol 一致性有问题"
                   % check["audit"]["path"])
    if check["valid"]:
        result.add("info", "connection_check_confirmed",
                   "连接核对有效（指纹 %s）"
                   % str(check.get("fingerprint_current") or "")[:12])
        return
    if check.get("audit") and check["audit"].get("ok") and check.get("present"):
        result.add("warning", "connection_check_audit_stale",
                   "表面审计（%s）是针对记录时的几何做的；当前 geometry.in 已与记录"
                   "不符，审计结论不能覆盖新几何" % check["audit"]["path"])

    severity = "error" if config.connection_check else "warning"
    deviation_geom = check.get("deviation_geom_A")
    deviation_idx = check.get("deviation")
    tolerance = float(config.connection_check_deviation)
    accept = (float(config.accept_deviation)
              if config.accept_deviation is not None else None)
    if deviation_geom is None:
        result.add(severity, "connection_check_stale_unquantified",
                   "连接核对记录已失效（%s），且记录里没有可比的表面原子坐标或当前"
                   "几何不可读，无法确认几何只做了无关改动：须按当前几何重新核对"
                   % (check.get("reason") or "指纹不符"))
        return
    if (accept is not None and deviation_geom <= accept
            and (deviation_idx is None or deviation_idx <= tolerance)):
        result.accepted = True
        result.add("warning", "connection_check_deviation_accepted",
                   "连接核对记录绑定的几何已被改写；表面原子最大位移 %.3f Å ≤ "
                   "accept_deviation %.3f Å：显式人工豁免（报告必须标注这是人工豁免，"
                   "不是连接核对有效）" % (deviation_geom, accept), deviation=deviation_geom)
        return
    result.add(severity, "connection_check_geometry_changed",
               "连接核对记录绑定的几何已被改写（当前 geometry.in 指纹与记录不符）："
               "表面原子最大位移 %.3f Å，索引偏差 %s；须按当前几何重新核对"
               % (deviation_geom,
                  "不可量化" if deviation_idx is None else "%.3f" % deviation_idx),
               deviation=deviation_geom)


# --------------------------------------------------------------------------- #
# 运行参数溯源（P0-1）
# --------------------------------------------------------------------------- #
_NOT_FAMILY_ONLY = object()


def _family_drift(config: Any, spec: Mapping[str, Any]) -> Any:
    """协议漂移是否只来自 ``molecule.family``；是则返回 ``(run 时, 当前)``。

    ``family`` 只是判据标定标注（决定哪些判据适用），不进入任何物理计算，
    事后补登记（如把 ``null`` 改成 ``BPY``）不应把整条 run 判成"参数变了"。
    验证方式：把 run_spec 快照里的 family 塞回当前配置重算协议指纹，若与
    run 开始时记录的一致，就说明除 family 外的物理参数逐个相同。

    任何异常（配置不是 dataclass、快照缺 config、哈希算不出）都返回哨兵，
    按"不是只有 family 漂移"处理 —— fail-closed。
    """
    run_family: Any = None
    cfg = spec.get("config")
    if isinstance(cfg, Mapping):
        molecule = cfg.get("molecule")
        if isinstance(molecule, Mapping):
            run_family = molecule.get("family")
    stored = spec.get("protocol_sha256")
    try:
        patched = replace(
            config, molecule=replace(config.molecule, family=run_family))
        if stored and protocol_sha256(patched) == stored:
            return run_family, getattr(config.molecule, "family", None)
    except Exception:  # noqa: BLE001 - 非 dataclass / 缺字段一律 fail-closed
        return _NOT_FAMILY_ONLY
    return _NOT_FAMILY_ONLY


def _molecule_content_drift(spec: dict, config: Any) -> tuple[str, str] | None:
    """分子几何在 run 开始后是否变化（内容哈希比对）。

    协议指纹的 schema 演进判断只能比较"两侧都存在的键"：快照 config 里的
    ``molecule`` 是 ``xyz`` 路径键，当前协议子集里是 ``xyz_sha256``，任何坐标
    改动都会退化成"只在单侧出现的键"，被误判成记录方式演进。run_spec 顶层另行
    保存了 ``molecule.sha256``（``provenance.run_spec_payload``），这里先做内容
    比对：两侧都有且不同 -> 物理漂移；任一侧拿不到 -> 返回 ``None``，交回既有
    family/schema 逻辑（fail-closed）。
    """
    snapshot = spec.get("molecule")
    if not isinstance(snapshot, Mapping):
        return None
    recorded = snapshot.get("sha256")
    if not isinstance(recorded, str) or not recorded:
        return None
    try:
        xyz = config.molecule_xyz()
    except Exception:  # noqa: BLE001 - 配置不完整交给其它检查
        return None
    if xyz is None:
        return None
    current = sha256_file(xyz)
    if not current or current == recorded:
        return None
    return recorded, current


def _schema_shape_drift(spec: dict, config: Any) -> dict | None:
    """协议指纹不同但只是 schema 形状演进时，返回比对明细；否则 None。

    代码升级会给协议子集新增/移除只影响记录方式的键（``stable_check``、
    ``xyz``→``xyz_sha256``、``library_dir`` 等），此时哈希必然变，但物理参数
    没变。判据：两侧都有的键取值全同 + :data:`PROTOCOL_CRITICAL` 一个不缺 +
    确实存在只在单侧的键（否则哈希不同就无法解释，仍按漂移 fail-closed）。
    """
    stored_config = spec.get("config")
    if not isinstance(stored_config, dict):
        return None
    stored = {key: stored_config.get(key) or {}
              for key in ("molecule", "electrode", "transport")}
    if stored["molecule"].get("broken_symmetry") and (spec.get("protocol_schema") or 0) < 3:
        stored["molecule"] = dict(stored["molecule"], fixed_spin_moment=False)
    try:
        current = protocol_components(config)
    except Exception:  # noqa: BLE001 - 复核不应因配置对象异常崩掉
        return None
    comparison = compare_protocol_configs(stored, current)
    if comparison["differences"] or comparison["critical_missing"]:
        return None
    if not (comparison["only_run"] or comparison["only_now"]):
        return None
    comparison["run_schema"] = spec.get("protocol_schema")
    comparison["now_schema"] = PROTOCOL_SCHEMA
    return comparison


def _provenance_review(result: ReviewResult, run_dir: Path, config: Any) -> None:
    """检查 ``run_spec.json``：缺失/重建只告警，协议漂移是阻断项。"""
    spec = load_run_spec(run_dir)
    if spec is None:
        result.add(
            "warning", "provenance_missing",
            "run_spec.json 缺失：无法证明本次复核对应 run 开始时的参数快照")
        return
    if spec.get("reconstructed"):
        result.add(
            "warning", "provenance_reconstructed",
            "run_spec.json 是事后重建（reconstructed=true），不是原始参数快照")
    stored = spec.get("protocol_sha256")
    if config is not None:
        try:
            current = protocol_sha256(config)
        except Exception as exc:  # noqa: BLE001 - 复核不应因配置对象异常崩掉
            result.add("warning", "provenance_check_failed",
                       "无法计算当前配置的协议指纹: %s" % exc)
            return
        if stored and current != stored:
            drift = _family_drift(config, spec)
            if drift is not _NOT_FAMILY_ONLY:
                family_run, family_now = drift
                result.add(
                    "warning", "provenance_family_relabel",
                    "run_spec.protocol_sha256=%s，当前配置=%s；两者差异仅在 "
                    "molecule.family（run 时 %r → 当前 %r）。family 只决定判据"
                    "适用族、不改变物理协议（几何/电极/输运参数一致），本次复核"
                    "按当前标注重算判据"
                    % (str(stored)[:12], current[:12], family_run, family_now),
                    run_spec_protocol=stored, current_protocol=current,
                    family_run=family_run, family_current=family_now)
            else:
                content = _molecule_content_drift(spec, config)
                shaped = None if content is not None else _schema_shape_drift(spec, config)
                if content is not None:
                    run_sha, now_sha = content
                    result.add(
                        "error", "provenance_drift",
                        "分子几何在 run 开始后发生变化：run_spec.molecule.sha256=%s，"
                        "当前分子文件=%s；同一路径下的坐标已不同，本次结果不能按原"
                        "几何解读（需重建 run 或显式豁免）"
                        % (run_sha[:12], now_sha[:12]),
                        run_spec_protocol=stored, current_protocol=current,
                        run_spec_molecule_sha256=run_sha,
                        current_molecule_sha256=now_sha)
                elif shaped is not None:
                    result.add(
                        "warning", "provenance_schema_evolved",
                        "run_spec.protocol_sha256=%s，当前配置=%s；协议 schema 已演进"
                        "（run 时 %s → 当前 %s），两侧都存在的 %d 个键取值完全相同，"
                        "仅 %d 个键只在 run 侧、%d 个只在当前侧。属记录方式变化，"
                        "不是物理参数变化"
                        % (str(stored)[:12], current[:12],
                           shaped.get("run_schema"), shaped.get("now_schema"),
                           shaped["shared"], len(shaped["only_run"]),
                           len(shaped["only_now"])),
                        run_spec_protocol=stored, current_protocol=current,
                        **shaped)
                else:
                    result.add(
                        "error", "provenance_drift",
                        "run_spec.protocol_sha256=%s，当前配置=%s；配置在 run 开始后发生"
                        "物理相关变化，本次结果不能按原参数解读（需重建 run 或显式豁免）"
                        % (str(stored)[:12], current[:12]),
                        run_spec_protocol=stored, current_protocol=current)


def _spin_review(result: ReviewResult, run_dir: Path, config: Any) -> None:
    """开壳层的可读性：多重度、是否钉住总自旋、α/β 通道是否还在。

    只产出展示字段与 WARN/INFO，不改任何数值判定 —— 判据族对开壳层未校准，
    这一点本身要作为 warning 让评审者看到，而不是藏在 results.json 里。
    """
    molecule = getattr(config, "molecule", None)
    multiplicity = getattr(molecule, "multiplicity", None)
    charge = getattr(molecule, "charge", None)
    fixed = getattr(molecule, "fixed_spin_moment", None)
    broken = getattr(molecule, "broken_symmetry", None)
    run_spec = load_run_spec(run_dir)
    spec_mol = ((run_spec or {}).get("config") or {}).get("molecule") or {}
    if multiplicity is None or charge is None:
        if multiplicity is None:
            multiplicity = spec_mol.get("multiplicity")
        if charge is None:
            charge = spec_mol.get("charge")
        if fixed is None:
            fixed = spec_mol.get("fixed_spin_moment")
        if broken is None:
            broken = spec_mol.get("broken_symmetry")
    try:
        multiplicity = int(multiplicity) if multiplicity is not None else None
    except (TypeError, ValueError):
        multiplicity = None
    broken = bool(broken)
    if broken:
        fixed = recorded_bs_constraint(run_dir, run_spec,
                                       spec_mol.get("fixed_spin_moment", fixed))
    elif fixed is None:
        # provenance 把默认值 True 省掉了，缺省即按 True 解释。
        fixed = True
    te = run_dir / "aitranss_te" / "TE.dat"
    te_present = te.is_file()
    channels = None
    if te_present:
        try:
            from .landauer_spin import read_te_channels
            _, channels = read_te_channels(te)
        except (OSError, ValueError) as exc:
            result.add("error", "spin_te_unreadable",
                       "TE.dat 自旋通道不可读，自旋占比不可得: %s" % exc)
    raw: Any = None
    results_path = run_dir / "junction_analyze" / "results.json"
    if (not te_present or channels is not None) and results_path.is_file():
        try:
            payload = json.loads(results_path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            result.add("info", "spin_results_unreadable",
                       "junction_analyze/results.json 不可解析，自旋块不可得: %s" % exc)
            payload = None
        if isinstance(payload, Mapping):
            raw = payload.get("spin")
    if raw is None and channels is not None:
        raw = {"channels": channels, "source": str(te)} if te_present else None
    summary = normalize_spin(raw, multiplicity=multiplicity, charge=charge,
                             fixed_spin_moment=fixed if ((multiplicity or 1) > 1 or broken)
                             else None,
                             broken_symmetry=broken)
    if summary is not None:
        result.spin = summary
    for item in spin_findings(summary, multiplicity=multiplicity, te_present=te_present,
                              broken_symmetry=broken):
        extra = {k: v for k, v in item.items()
                 if k not in ("severity", "code", "message")}
        result.add(item["severity"], item["code"], item["message"], **extra)
    # 位置证据使用逐原子绝对矩，防止分子内正负局部矩相消后误报电极局域。
    partition = read_partition(run_dir)
    if partition is not None and ((multiplicity or 1) > 1 or broken):
        groups = partition.get("groups")
        molecule_group = groups.get("molecule") if isinstance(groups, Mapping) else None
        message = molecular_evidence_text(partition, broken_symmetry=broken)
        if broken:
            result.add("info", "broken_symmetry_local_moments",
                       message + "。FHI-aims 单行列式不提供 ⟨S²⟩/NOON。",
                       spin_partition=partition)
        elif isinstance(molecule_group, Mapping):
            share = off_molecule_share(partition, broken_symmetry=broken)
            if share is not None:
                result.add("info", "spin_localized_off_molecule",
                           message + "。分子占全结逐原子绝对磁矩和的 %.2f%%。" % (100 * share),
                           spin_partition=partition)
            else:
                result.add("info", "spin_molecular_moments", message, spin_partition=partition)


# --------------------------------------------------------------------------- #
# 主入口
# --------------------------------------------------------------------------- #
def review_run(target: Any, *, force: bool = True,
               accept_deviation: float | None = None,
               output: str | Path | None = None,
               geometry: str | Path | None = None,
               metadata: Mapping[str, Any] | None = None,
               stage: str | None = None,
               review_config: ReviewConfig | Mapping[str, Any] | None = None,
               config: Any = None) -> ReviewResult:
    """执行结构/A2 复核并写 ``review.json``。

    Parameters
    ----------
    target:
        run 目录，或 :class:`smj.config.RunConfig`（取其 ``review`` 配置与
        ``run_dir``）。
    force:
        ``review.json`` 已存在时，``False`` 跳过写入（返回已有路径）；默认覆盖。
    accept_deviation:
        显式人工豁免阈值（覆盖 ``ReviewConfig.accept_deviation``）。
    """
    run_dir, cfg = _run_dir_of(target)
    if cfg is None and config is not None:
        cfg = config
    if cfg is None:
        cfg_path = run_dir / "smj.yaml"
        if cfg_path.is_file():
            try:
                from .config import load_config
                cfg = load_config(cfg_path)
            except Exception:  # noqa: BLE001 —— 旧 run 配置可能不再合法
                cfg = None

    review_cfg = getattr(cfg, "review", None) if cfg is not None else None
    if review_config is not None:
        if isinstance(review_config, Mapping):
            review_cfg = ReviewConfig(**{k: v for k, v in review_config.items()
                                         if k in ReviewConfig.__dataclass_fields__})
        else:
            review_cfg = review_config
    review_cfg = review_cfg or ReviewConfig()
    if accept_deviation is not None:
        review_cfg = ReviewConfig(connection_check=review_cfg.connection_check,
                                  connection_check_deviation=review_cfg.connection_check_deviation,
                                  auto_connection_check=review_cfg.auto_connection_check,
                                  accept_deviation=float(accept_deviation))

    result = ReviewResult(run_id=getattr(cfg, "name", None) or run_dir.name)
    backend = getattr(getattr(cfg, "transport", None), "backend", None)
    recorded, _ = _load_json(run_dir / "state.json")
    if not backend and not recorded:
        snapshot = load_run_spec(run_dir) or {}
        backend = ((snapshot.get("config") or {}).get("transport") or {}).get("backend")
    if backend == "transiesta" or (recorded or {}).get("backend") == "transiesta":
        from .siesta.checks import LABELS
        from .siesta.report import evidence
        from .state import DONE_STATUSES, OPTIONAL_STAGES, RunState
        state = RunState.load(run_dir / "state.json", run=result.run_id, backend=backend)
        # 可选阶段（ΔSCF）在 state 里可能只剩阶段记录、extra 标记已丢；
        # 已完成的记录必须重新进 order，否则 review 看不到 IP/EA。
        state.sync_optional(tuple(name for name in OPTIONAL_STAGES
                                  if name in state.stages
                                  and state.stages[name].status in DONE_STATUSES))
        audit = evidence(run_dir, state, cfg)
        result.siesta = {"physics_verdict": audit["physics_verdict"],
                         "original_verdict": audit["original_verdict"], "checks": audit["checks"],
                         "engineering_passed": not audit["issues"], "stages": audit["stages"],
                         "contacts": audit["contacts"], "transport": audit["transport"],
                         "dscf": audit.get("dscf"), "kconv": audit.get("kconv")}
        for name, issue in audit["issues"].items():
            result.add("error", "siesta_stage", f"{name}: {issue}", stage=name)
        for row in audit["checks"]:
            if row["status"] in ("failed", "invalid"):
                result.add("error", "siesta_convergence",
                           f"{LABELS[row['axis']]}：{row['status']}（{row.get('reason') or '数值检查未通过'}）")
        verdict = audit["physics_verdict"]
        if verdict != "passed":
            result.add("error" if verdict == "failed" else "warning", "siesta_convergence",
                       f"物理判定 {verdict}：未用数值检查覆盖归档判定")
        result.finalize()
        target_path = Path(output) if output else run_dir / "review.json"
        previous, _ = _load_json(target_path)
        result.review_path = str(target_path)
        result.written = (force or not previous or previous.get("siesta") != result.siesta
                          or previous.get("issues") != result.issues)
        if result.written:
            _write_json(result.to_dict(), target_path)
        return result
    build_dir = None
    if stage:
        candidate = Path(stage)
        if not candidate.is_absolute():
            candidate = run_dir / candidate
        if candidate.is_dir():
            build_dir = candidate
        else:
            # 旧名 ``au60_build`` / 尺寸名 ``au20_build`` 走兼容回退。
            try:
                key = normalize_stage(str(stage))
            except SmjError:
                key = None
            if key is not None:
                fallback = RunLayout(run_dir).stage_dir(key)
                if fallback.is_dir():
                    build_dir = fallback
    if build_dir is None:
        build_dir = find_build_dir(run_dir)
    if review_cfg.auto_connection_check:
        _auto_connection_check(result, run_dir, build_dir, review_cfg)
    _structure_review(result, build_dir, geometry=geometry, metadata=metadata,
                      require_two_sides=review_cfg.require_two_sides)
    _structure_checkpoint_issues(result, run_dir)
    _connection_check_review(result, build_dir, review_cfg)
    _provenance_review(result, run_dir, cfg)
    _spin_review(result, run_dir, cfg)
    _thermal_review(result, run_dir, cfg)
    result.finalize()
    # 供 Mapping 接口（CLI 的 _as_mapping 走 dict(result)）拿到本次实际配置。
    result.config_used = review_cfg

    target_path = Path(output) if output else (run_dir / "review.json")
    result.review_path = str(target_path)
    result.written = not (target_path.exists() and not force)
    payload = result.to_dict(review_cfg)
    if result.written:
        result.review_path = str(_write_json(payload, target_path))
    return result


#: 兼容别名（CLI 首选名是 review_run；备用 run_review/review）。
review = review_run
run_review = review_run
# --------------------------------------------------------------------------- #
# 热导链（M5-T2, 2026-11-23）
#
# 热导 run 走独立分支：判据定义在 `smj.junction.criteria`，数值评估在
# `smj.phonon.checks`，这里只做"翻译"——把 checks 翻成 issues 与结论。
#
# 三条硬约束：
# 1. `thermal.json` 不存在时**只记 info**：既有电子 run 的 review 结论必须
#    零变化（devplan §4 的 M5 门禁）。
# 2. 缺证据 → `inconclusive`，不判 passed（方案 §11）。
# 3. 热导与电子的产物不混谈：`G_ph` 与 `G/G0` 来自两套几何，report 里
#    必须显式标注，review 里也不把它们拼成一个结论。
# --------------------------------------------------------------------------- #

def _thermal_relax_evidence(run_dir: Path) -> tuple[float | None, str | None]:
    """从 `thermal_relax/` 取 `max|F|` 与 `sc_accuracy_forces`。

    直接读 aims.out 的最后一个力块（`phonon.forces.read_forces`），而不是
    相信阶段 results —— review 的职责是独立复核。
    """
    relax_dir = run_dir / "thermal_relax"
    max_force: float | None = None
    aims_out = relax_dir / "aims.out"
    if aims_out.is_file():
        try:
            from .phonon.forces import read_forces
            forces = read_forces(aims_out)
            import numpy as _np
            max_force = float(_np.max(_np.linalg.norm(forces, axis=1)))
        except (ValueError, OSError):
            max_force = None
    sc_forces: str | None = None
    control = relax_dir / "control.in"
    if control.is_file():
        for line in control.read_text(encoding="utf-8", errors="replace").splitlines():
            stripped = line.strip()
            if stripped.startswith("sc_accuracy_forces"):
                parts = stripped.split()
                if len(parts) >= 2:
                    sc_forces = parts[1]
                break
    return max_force, sc_forces


def _thermal_lead_match(run_dir: Path, cfg: Any) -> bool | None:
    """用分析阶段的资产、几何与冻结层分区检查匹配。"""
    from .phonon.assets import lead_boundary, read_device_structure, resolve_lead_fc_path
    from .phonon.fc import load_lead_fc

    thermal = getattr(cfg, "thermal", None)
    if thermal is None:
        return None
    geometry = run_dir / "thermal_fc" / "geometry.in"
    if not geometry.is_file():
        geometry = run_dir / "thermal_device" / "geometry.in"
    try:
        lead = load_lead_fc(resolve_lead_fc_path(thermal.lead_fc))
        archived = run_dir / "thermal_analyze" / "thermal.json"
        if archived.is_file():
            used = json.loads(archived.read_text(encoding="utf-8")).get("lead_fc_sha256")
            if used is not None and used != lead.sha256:
                return False
        meta_file = run_dir / "thermal_device" / "device_metadata.json"
        meta = json.loads(meta_file.read_text(encoding="utf-8"))
        elements, _, lattice = read_device_structure(geometry)
        lead_boundary(lead, meta, elements, lattice, thermal.fc.cutoff)
    except (OSError, KeyError):
        return None
    except (IndexError, TypeError, ValueError):
        return False
    spec = meta.get("spec") or {}
    if not (lattice or meta.get("lattice") or {"in_plane", "a_lattice_A"} <= spec.keys()):
        return None
    return True


def _thermal_review(result: ReviewResult, run_dir: Path, cfg: Any) -> None:
    """热导链的机械判定（只读、可重复）。"""
    path = run_dir / "thermal_analyze" / "thermal.json"
    if not path.is_file():
        result.thermal = {"available": False,
                          "reason": "thermal_analyze/thermal.json 不存在（该 run 没跑热导链）"}
        result.add("info", "thermal_absent",
                   "没有 thermal.json：该 run 未跑热导链，热导判据不适用")
        return
    try:
        from .analysis import read_thermal
        thermal_digest = sha256_file(path)
        thermal, warnings = read_thermal(path)
        if thermal_digest is None or thermal_digest != sha256_file(path):
            raise ValueError("thermal.json 缺少可核验摘要或读取期间发生变化")
    except ValueError as exc:
        result.thermal = {"available": False, "reason": str(exc)}
        result.add("error", "thermal_unreadable",
                   "thermal.json 不可用，热导结论无从判定：%s" % exc)
        return
    for message in warnings:
        result.add("info", "thermal_schema_warning", message)

    from .phonon.checks import evaluate_thermal
    max_force, sc_forces = _thermal_relax_evidence(run_dir)
    lead_match = _thermal_lead_match(run_dir, cfg)
    asym = thermal.get("fc_asymmetry")
    outcome = evaluate_thermal(
        thermal,
        relax_max_force=max_force,
        relax_sc_accuracy_forces=sc_forces,
        lead_cell_match=lead_match,
        fc_asymmetry=float(asym) if isinstance(asym, (int, float)) else None,
    )

    g_ph = float(thermal["g_ph_pw_per_k"])
    result.thermal = {
        "available": True,
        "thermal_sha256": thermal_digest,
        "verdict": outcome["verdict"],
        "g_ph_pw_per_k": g_ph,
        "g_quantum_pw_per_k": float(thermal["g_quantum_pw_per_k"]),
        "n_channels_effective": float(thermal["n_channels_effective"]),
        "temperature_K": float(thermal["temperature_K"]),
        "n_atoms": int(thermal["n_atoms"]),
        "zt": thermal.get("zt"),
        "checks": outcome["checks"],
        "failed": outcome["failed"],
        "inconclusive": outcome["inconclusive"],
    }

    for check in outcome["checks"]:
        if check["passed"] is True:
            continue
        name = check["name"]
        if check["passed"] is False and check["gate"] == "error":
            result.add("error", name, "%s 未过：%s" % (name, check["detail"]))
        elif check["passed"] is False:
            result.add("warning", name,
                       "%s 未过（warn 级）：%s" % (name, check["detail"]))
        else:
            result.add("warning", "thermal_evidence_missing",
                       "%s 缺证据：%s" % (name, check["detail"]))

    verdict = outcome["verdict"]
    if verdict == "inconclusive":
        result.add("warning", "thermal_inconclusive",
                   "热导结论为 inconclusive（不是 passed）：%s"
                   % ", ".join(outcome["inconclusive"]))
    elif verdict == "failed":
        result.add("error", "thermal_failed",
                   "热导结论为 failed：%s" % ", ".join(outcome["failed"]))
