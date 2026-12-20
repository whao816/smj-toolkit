"""收敛扫描的纯核心：轴解析、变体展开、写盘自检、对照判定。

这里只放**不碰命令行、不提交作业**的部分；`scripts/scan_convergence.py` 是它的
薄包装（保留按路径导入与 CLI 行为），`smj contacts` 也复用同一套计划机件——
wheel 不含 `scripts/`，安装态的命令只能 import 包内代码，复制一份必漂。

设计取舍与脚本 docstring 一致：

- **不猜物理**：只认 ``section.key=值1,值2`` 点路径覆盖，拿哪些轴由调用者决定。
- **基组档位就是路径**：``cluster.species_dir``（别名 ``paths.species_dir``）。
- **变体配置必须能读回来**：轴键先按 ``smj.config`` 字段表校验；路径值绝对化，
  写盘后回读自检，避免「轴写了但没生效」的假收敛。
- **路径键**绝对化，其余值原样；``siesta.contact.<side>.<key>`` 属于四级轴，
  字段表由 ``siesta.geometry`` 自己校验。
"""
from __future__ import annotations

import hashlib
import itertools
import math
import json
import os
import re
from pathlib import Path
from typing import Callable

import yaml

from .config import ConfigError, known_keys, load_config

SCHEMA = "smj.convergence-scan.v1"
#: 阶段产物的正式位置：junction_analyze 阶段写 results.json。
STAGE_RESULTS = "junction_analyze/results.json"
#: 旧数据里可能只有 analysis.json（report 兼容读取），汇总时回退。
LEGACY_ANALYSIS = "junction_analyze/analysis.json"
#: 判「收敛」的默认阈值：相邻两档相对变化 < 5%。
DEFAULT_TOL = 0.05
#: 对照表里关心的量（与 analysis.json / demo-reference.json 同名）。
METRICS = ("S_uV_per_K", "log10_G_over_G0_like", "ZT_electronic", "k_e_pW_per_K", "G_over_G0")
#: 需要绝对化的路径键：变体目录与基线目录不同，相对路径会解析到错误位置。
PATH_KEYS = ("molecule.xyz", "cluster.species_dir", "paths.species_defaults",
             "paths.species_dir", "paths.templates")
#: SIESTA 接触轴：``siesta.contact.<side>.<key>``（字段表见 ``siesta.geometry``）。
CONTACT_SIDES = ("left", "right")
CONTACT_KEYS = ("motif", "site", "height", "movable_tip_atoms")


class ScanError(ValueError):
    """扫描规格不合法（轴解析失败、重名、缺基线）。"""


def typed(text: str) -> object:
    """把命令行里的字符串还原成 bool/int/float/None/str，支持 ``[a,b,c]`` 列表。

    列表值用于 ``transport.energy_window`` 这类三元组轴；括号/引号里的逗号
    不会被当成取值分隔符（见 :func:`_split_values`）。
    """
    raw = text.strip()
    low = raw.lower()
    if low in ("true", "false"):
        return low == "true"
    if low in ("none", "null"):
        return None
    if raw[:1] in ("[", "{") or (len(raw) >= 2 and raw[0] in ("'", '"') and raw[-1] == raw[0]):
        try:
            return yaml.safe_load(raw)
        except yaml.YAMLError:
            pass
    for cast in (int, float):
        try:
            return cast(raw)
        except ValueError:
            continue
    return raw


def _split_values(text: str) -> list[str]:
    """按顶层逗号切分取值；``[...]``/``{...}`` 与引号内部不切。"""
    parts: list[str] = []
    buffer: list[str] = []
    depth = 0
    quote: str | None = None
    for char in text:
        if quote is not None:
            buffer.append(char)
            if char == quote:
                quote = None
            continue
        if char in ("'", '"'):
            quote = char
            buffer.append(char)
            continue
        if char in "[{(":
            depth += 1
            buffer.append(char)
            continue
        if char in "]})":
            depth = max(0, depth - 1)
            buffer.append(char)
            continue
        if char == "," and depth == 0:
            parts.append("".join(buffer))
            buffer = []
            continue
        buffer.append(char)
    parts.append("".join(buffer))
    return [part.strip() for part in parts if part.strip()]


def parse_axis(text: str) -> tuple[str, list[object]]:
    """``electrode.nlayers=3,4,5`` → ``("electrode.nlayers", [3, 4, 5])``。

    取值可以是列表：``transport.energy_window=[-1,0.005,1],[-2,0.005,2]``。
    """
    if "=" not in text:
        raise ScanError("轴必须写成 section.key=v1,v2,…，收到 %r" % text)
    key, values = text.split("=", 1)
    key = key.strip()
    if not key or "." not in key:
        raise ScanError("轴名必须是 section.key 形式，收到 %r" % key)
    parsed = [typed(part) for part in _split_values(values)]
    if not parsed:
        raise ScanError("轴 %s 没有取值" % key)
    seen: list[object] = []
    for value in parsed:
        if value not in seen:
            seen.append(value)
    return key, seen


def set_path(data: dict, key: str, value: object) -> None:
    """按点路径写嵌套 dict（中间层缺失就建）。"""
    parts = key.split(".")
    node = data
    for part in parts[:-1]:
        child = node.get(part)
        if not isinstance(child, dict):
            child = {}
            node[part] = child
        node = child
    node[parts[-1]] = value


def get_path(data: dict, key: str) -> object:
    node: object = data
    for part in key.split("."):
        if not isinstance(node, dict) or part not in node:
            return None
        node = node[part]
    return node


def variant_name(index: int, values: dict[str, object]) -> str:
    """``v003__nlayers-5__species_dir-tight``：目录名自带轴值，肉眼可读。"""
    pieces = ["v%03d" % index]
    for key, value in values.items():
        leaf = key.split(".")[-1]
        if isinstance(value, (list, tuple)):
            shown = "-".join(str(item) for item in value)
        else:
            shown = "None" if value is None else str(value)
        # 目录里塞完整路径太长，只留末段；完整值记在 scan.json 里。
        shown = shown.replace("\\", "/").rstrip("/").split("/")[-1] or "root"
        pieces.append("%s-%s" % (leaf, shown))
    return "__".join(pieces)


def _slurm_variant_name(base_path: Path, out_dir: Path, config: dict, index: int) -> str:
    """远端共用 run 根目录，用基线和扫描目录区分研究，用完整配置区分工况。"""
    identity = [str(base_path.resolve()), str(out_dir.resolve()), config]
    encoded = yaml.safe_dump(identity, sort_keys=True).encode("utf-8")
    digest = hashlib.sha256(encoded).hexdigest()[:12]
    suffix = f"-v{index:03d}-{digest}"
    base_name = str(config["run"].get("name") or "scan")
    prefix = re.sub(r"[^A-Za-z0-9]+", "-", base_name).strip("-") or "scan"
    return prefix[:40 - len(suffix)].rstrip("-") + suffix


def _absolute(value: object, base_dir: Path) -> object:
    """把路径字符串扩成绝对路径；其余值原样返回。"""
    if not isinstance(value, str) or not value:
        return value
    text = os.path.expanduser(os.path.expandvars(value))
    path = Path(text)
    return str(path if path.is_absolute() else (base_dir / path).resolve())


def _absolutize(config: dict, base_dir: Path) -> None:
    siesta = config.get("siesta") or {}
    for key in ("electrode_reuse", "reuse_relax_from", "reuse_scf_from", "fixed_geometry_from"):
        if siesta.get(key):
            siesta[key] = _absolute(siesta[key], base_dir)
    pseudos = siesta.get("pseudopotentials") or {}
    for element, path in pseudos.items():
        pseudos[element] = _absolute(path, base_dir)
    for key in PATH_KEYS:
        value = get_path(config, key)
        if value is None:
            continue
        set_path(config, key, _absolute(value, base_dir))


def _canonicalize_paths(config: dict) -> None:
    """``paths.species_dir`` 是 ``paths.species_defaults`` 的兼容别名。"""
    paths = config.get("paths")
    if not isinstance(paths, dict) or "species_dir" not in paths:
        return
    value = paths.pop("species_dir")
    if value:
        paths["species_defaults"] = value


def axis_problem(key: str) -> str | None:
    """轴键必须是 ``smj.config`` 认得的 ``section.key``；否则返回原因。

    唯一例外是 SIESTA 接触轴 ``siesta.contact.<left|right>.<key>``——它的字段表
    在 ``siesta.geometry`` 里，这里只校验形状，避免把两层结构压平。
    """
    parts = key.split(".")
    if len(parts) == 4 and parts[0] == "siesta" and parts[1] == "contact":
        side, leaf = parts[2], parts[3]
        if side not in CONTACT_SIDES:
            return "接触轴必须是 siesta.contact.left.* 或 siesta.contact.right.*"
        if leaf not in CONTACT_KEYS:
            return "siesta.contact.%s 没有字段 %r（可用：%s）" % (
                side, leaf, ", ".join(CONTACT_KEYS))
        return None
    if len(parts) != 2:
        return "轴名必须是 section.key 形式"
    section, leaf = parts
    allowed = known_keys().get(section)
    if allowed is None:
        return "未知配置段 %r" % section
    if leaf not in allowed:
        return "配置段 %s 没有字段 %r" % (section, leaf)
    return None


def _resolved_value(config: object, key: str) -> object:
    """按点路径取 ``load_config`` 解析后的值（``paths.species_dir`` 走别名）。"""
    if key == "paths.species_dir":
        return config.paths.species_defaults
    parts = key.split(".")
    if parts and parts[0] == "siesta":
        node: object = getattr(config, "siesta", None)
        for part in parts[1:]:
            if not isinstance(node, dict) or part not in node:
                return None
            node = node[part]
        return node
    section, _, leaf = key.partition(".")
    node = getattr(config, section, None)
    return getattr(node, leaf, None) if node is not None else None


def build_plan(base_path: Path, axes: list[tuple[str, list[object]]],
               out_dir: Path, *, constants: dict[str, object] | None = None,
               mutate: Callable[[dict], None] | None = None) -> dict:
    """把轴组合展开成变体清单（纯计算，不落盘）。

    ``mutate`` 在轴与常量写完之后、路径绝对化之前逐个变体调用，用来做
    「左电极接触镜像到右电极」这类整段复制。
    """
    if not axes:
        raise ScanError("至少要给一个 --axis")
    keys = [key for key, _ in axes]
    if len(set(keys)) != len(keys):
        raise ScanError("轴重复: %s" % keys)
    for key in keys:
        problem = axis_problem(key)
        if problem is not None:
            raise ScanError("轴 %s 不可用：%s；基组档位请用 cluster.species_dir 或 "
                            "paths.species_defaults" % (key, problem))
    base_path = Path(base_path)
    base = yaml.safe_load(base_path.read_text(encoding="utf-8")) or {}
    if not isinstance(base, dict):
        raise ScanError("%s 不是 mapping 配置" % base_path)
    base_dir = base_path.parent.resolve()
    variants: list[dict] = []
    for index, combo in enumerate(itertools.product(*[values for _, values in axes]), start=1):
        values = dict(zip(keys, combo))
        config = yaml.safe_load(yaml.safe_dump(base, allow_unicode=True)) or {}
        for key, value in (constants or {}).items():
            set_path(config, key, value)
        for key, value in values.items():
            set_path(config, key, value)
        if mutate is not None:
            mutate(config)
        _absolutize(config, base_dir)
        _canonicalize_paths(config)
        config.setdefault("run", {})
        if not isinstance(config["run"], dict):
            raise ScanError("配置里的 run 段不是 mapping")
        mode = os.path.expandvars(str(config["run"].get("mode") or "slurm-ssh")).strip()
        if mode == "slurm-ssh":
            config["run"]["name"] = _slurm_variant_name(base_path, out_dir, config, index)
        else:
            config["run"]["name"] = variant_name(index, values)
        config["run"]["dir"] = "run"
        variants.append({"index": index, "name": config["run"]["name"],
                         "values": values, "config": config})
    return {"schema": SCHEMA, "base": str(base_path), "out_dir": str(out_dir),
            "axes": [{"key": key, "values": values} for key, values in axes],
            "constants": constants or {}, "variants": variants}


def _same_path(left: object, right: object) -> bool:
    if left is None or right is None:
        return left is right
    try:
        return Path(str(left)).resolve() == Path(str(right)).resolve()
    except OSError:
        return False


def _canonical(value: object) -> object:
    """把 tuple/list 归一成 list，便于比对配置回读值与计划值。"""
    if isinstance(value, (list, tuple)):
        return [_canonical(item) for item in value]
    return value


def _verify_variant(plan: dict, variant: dict, config: object, config_path: Path) -> None:
    """回读自检：轴真的写进了配置、路径真的存在、没有未知字段。"""
    unknown = [warning for warning in config.warnings if "未知字段" in warning]
    if unknown:
        raise ScanError("变体 %s 的 smj.yaml 含未知字段（%s）；轴键必须是真实配置键"
                        % (variant["name"], "；".join(unknown)))
    base_dir = Path(plan["base"]).parent.resolve()
    raw = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    for axis in plan["axes"]:
        key = axis["key"]
        planned = variant["values"].get(key)
        expected = _absolute(planned, base_dir) if key in PATH_KEYS else planned
        stored = get_path(raw, key)
        if stored is None and key == "paths.species_dir":
            stored = get_path(raw, "paths.species_defaults")
        parsed = _resolved_value(config, key)
        if isinstance(expected, str):
            same = _same_path(stored, expected) or _same_path(parsed, expected)
        else:
            expected_canonical = _canonical(expected)
            same = (_canonical(stored) == expected_canonical
                    or _canonical(parsed) == expected_canonical)
        if not same:
            raise ScanError("变体 %s 的轴 %s 实际解析为 %r，与计划值 %r 不一致"
                            % (variant["name"], key, stored, planned))
    base = yaml.safe_load(Path(plan["base"]).read_text(encoding="utf-8")) or {}
    for element, path in ((base.get("siesta") or {}).get("pseudopotentials") or {}).items():
        if config.resolve(config.siesta["pseudopotentials"][element]) != Path(_absolute(path, base_dir)):
            raise ScanError("变体赝势路径改变: %s" % element)
    for key in ("electrode_reuse", "reuse_relax_from", "reuse_scf_from", "fixed_geometry_from"):
        raw = (base.get("siesta") or {}).get(key)
        if raw and config.resolve(config.siesta[key]) != Path(_absolute(raw, base_dir)):
            raise ScanError("变体复用路径改变: %s" % key)
    base_xyz = get_path(base, "molecule.xyz")
    xyz = getattr(config, "molecule_xyz", lambda: None)()
    if xyz is not None and not Path(xyz).is_file() and base_xyz:
        if Path(str(_absolute(base_xyz, base_dir))).is_file():
            raise ScanError("变体 %s 的 molecule.xyz 不存在：%s" % (variant["name"], xyz))
    species = _resolved_value(config, "cluster.species_dir") or _resolved_value(config, "paths.species_defaults")
    base_species = (get_path(base, "cluster.species_dir")
                    or get_path(base, "paths.species_defaults")
                    or get_path(base, "paths.species_dir"))
    if species and not Path(str(species)).is_dir() and base_species:
        if Path(str(_absolute(base_species, base_dir))).is_dir():
            raise ScanError("变体 %s 的 species_dir 不存在：%s" % (variant["name"], species))


def write_plan(plan: dict) -> Path:
    out_dir = Path(plan["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    for variant in plan["variants"]:
        target = out_dir / variant["name"]
        target.mkdir(parents=True, exist_ok=True)
        config_path = target / "smj.yaml"
        config_path.write_text(
            yaml.safe_dump(variant["config"], allow_unicode=True, sort_keys=False),
            encoding="utf-8", newline="\n")
        try:
            config = load_config(config_path)
        except ConfigError as exc:
            raise ScanError("变体 %s 的 smj.yaml 读不回来：%s" % (variant["name"], exc)) from exc
        _verify_variant(plan, variant, config, config_path)
        variant["run_dir"] = str(config.run_dir)
    manifest = out_dir / "scan.json"
    public = dict(plan)
    public["variants"] = [
        {"index": v["index"], "name": v["name"], "values": v["values"],
         "dir": str(out_dir / v["name"]), "config": str(out_dir / v["name"] / "smj.yaml"),
         "run_dir": v["run_dir"]}
        for v in plan["variants"]
    ]
    manifest.write_text(json.dumps(public, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
                        encoding="utf-8", newline="\n")
    return manifest


def load_manifest(path: Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("schema") != SCHEMA:
        raise ScanError("%s 不是 %s 清单" % (path, SCHEMA))
    if not data.get("variants"):
        raise ScanError("%s 里没有变体" % path)
    return data


def _run_dir_for(variant: dict) -> Path:
    """变体的真实 run 目录：清单里记的值优先，否则按配置规则重算。"""
    stored = variant.get("run_dir")
    if stored:
        return Path(stored)
    config_path = variant.get("config")
    if config_path and Path(str(config_path)).is_file():
        try:
            return load_config(Path(str(config_path))).run_dir
        except ConfigError:
            pass
    return Path(variant["dir"]) / "run" / str(variant.get("name") or "run")


#: 公开别名：`smj contacts` 等命令要按同一套 run_dir 规则找产物。
run_dir_for = _run_dir_for



def variant_metrics(variant: dict) -> dict:
    """读一个变体的分析结果；缺文件就标 missing，不伪造 0。"""
    run_dir = _run_dir_for(variant)
    for relative in (STAGE_RESULTS, LEGACY_ANALYSIS):
        path = run_dir / relative
        if not path.is_file():
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            return {"status": "unreadable", "run_dir": str(run_dir),
                    "source": str(path), "values": {}, "error": str(exc)}
        if not isinstance(payload, dict):
            return {"status": "unreadable", "run_dir": str(run_dir),
                    "source": str(path), "values": {}}
        values = {key: payload.get(key) for key in METRICS}
        status = "ok" if any(value is not None for value in values.values()) else "empty"
        return {"status": status, "run_dir": str(run_dir), "source": str(path),
                "values": values}
    return {"status": "missing", "run_dir": str(run_dir), "values": {}}


def _relative(new: float, base: float) -> float:
    if base == 0:
        return float("inf") if new else 0.0
    return abs(new - base) / abs(base)


def _slice_change(prev: dict | None, nxt: dict | None) -> dict:
    """比较「其余轴取值相同」的一对切片。"""
    if prev is None or nxt is None:
        return {"status": "unmatched"}
    before, after = prev["metrics"], nxt["metrics"]
    if before.get("status") == "missing" or after.get("status") == "missing":
        return {"status": "missing"}
    if before.get("status") != "ok" or after.get("status") != "ok":
        return {"status": "incomplete"}
    detail: dict[str, float] = {}
    worst = 0.0
    for metric in METRICS:
        old, new = before["values"].get(metric), after["values"].get(metric)
        if old is None and new is None:
            continue
        if old is None or new is None or isinstance(old, bool) or isinstance(new, bool):
            return {"status": "incomplete", "metric": metric}
        try:
            a, b = float(old), float(new)
        except (TypeError, ValueError, OverflowError):
            return {"status": "incomplete", "metric": metric}
        if not (math.isfinite(a) and math.isfinite(b)):
            return {"status": "incomplete", "metric": metric}
        rel = _relative(b, a)
        detail[metric] = rel
        worst = max(worst, rel)
    if not detail:
        return {"status": "empty"}
    return {"status": "ok", "worst_relative_change": worst, "detail": detail}


def _merge_changes(prev_value: object, next_value: object, slices: list[dict],
                   tol: float) -> dict:
    bad = [item for item in slices if item["status"] != "ok"]
    if bad:
        statuses = sorted({item["status"] for item in bad})
        return {"from": prev_value, "to": next_value,
                "status": statuses[0] if len(statuses) == 1 else "incomplete",
                "slices": len(slices), "problems": statuses,
                "invalid_metrics": sorted({v["metric"] for v in bad if "metric" in v})}
    worst = max(item["worst_relative_change"] for item in slices)
    detail: dict[str, float] = {}
    for item in slices:
        for metric, rel in item["detail"].items():
            detail[metric] = max(detail.get(metric, 0.0), rel)
    return {"from": prev_value, "to": next_value, "worst_relative_change": worst,
            "converged": worst < tol, "detail": detail, "slices": len(slices)}


def compare_axis(axis: dict, rows: list[dict], tol: float) -> dict:
    """沿一条轴逐档比较，其余轴取值相同的行才配对（切片比较）。"""
    key = axis["key"]
    values = list(axis["values"])

    def token(value):
        return json.dumps(value, sort_keys=True, ensure_ascii=False)

    groups: dict[tuple, dict[str, dict]] = {}
    for row in rows:
        vals = row.get("values") or {}
        if key not in vals:
            continue
        signature = tuple(sorted((name, token(value)) for name, value in vals.items()
                                 if name != key))
        groups.setdefault(signature, {})[token(vals[key])] = row
    changes: list[dict] = []
    for prev_value, next_value in zip(values, values[1:]):
        slices = [_slice_change(by_value.get(token(prev_value)), by_value.get(token(next_value)))
                  for _, by_value in sorted(groups.items(), key=lambda item: str(item[0]))]
        if not slices:
            changes.append({"from": prev_value, "to": next_value, "status": "unmatched"})
        else:
            changes.append(_merge_changes(prev_value, next_value, slices, tol))
    if not changes:
        verdict = "insufficient"
    elif any(change.get("status") in ("missing", "unmatched", "incomplete", "empty")
             for change in changes):
        verdict = "incomplete"
    elif all(change.get("converged") for change in changes):
        verdict = "converged"
    else:
        verdict = "not-converged"
    return {"axis": axis["key"], "tolerance": tol, "verdict": verdict,
            "changes": changes}


def table(plan: dict, rows: list[dict]) -> str:
    header = ["变体"] + [axis["key"] for axis in plan["axes"]] + ["状态"] + list(METRICS)
    lines = [" | ".join(header), " | ".join("---" for _ in header)]
    for row in rows:
        cells = [row["name"]]
        cells += ["%s" % row["values"].get(axis["key"]) for axis in plan["axes"]]
        cells.append(row["metrics"]["status"])
        for metric in METRICS:
            value = row["metrics"]["values"].get(metric)
            cells.append("%.6g" % value if isinstance(value, (float, int)) else "-")
        lines.append(" | ".join(cells))
    return "\n".join(lines)
