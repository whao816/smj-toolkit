"""本地电极力常数（lead FC）：校验、溯源和导出。

公开版不附计算数据。thermal.lead_fc 指向用户自备的目录或 lead_fc.json；
auto 仅检查已有本地安装位置，不下载、不计算。与器件的匹配另由 lead_boundary 校验。
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np

from .device import fcc111_in_plane_vectors
from .fc import load_lead_fc

__all__ = [
    "BUNDLED_LEAD_FC_DIR",
    "lead_fc_dir",
    "lead_fc_info",
    "export_lead_fc",
    "resolve_lead_fc_path",
    "lead_boundary",
]

#: 兼容已有本地安装的资产目录。
BUNDLED_LEAD_FC_DIR = Path(__file__).resolve().parent / "data" / "au111_3x3_2layer"


def lead_fc_dir() -> Path:
    """返回已有安装的资产目录，缺失时不得使用替代数值。"""
    if not (BUNDLED_LEAD_FC_DIR / "lead_fc.json").is_file():
        raise FileNotFoundError(
            "未配置电极力常数；公开版不附此资产。请用 smj lead-fc --source DIR --show "
            "校验自备文件，并设置 thermal.lead_fc 指向该目录或 lead_fc.json")
    return BUNDLED_LEAD_FC_DIR


def resolve_lead_fc_path(value: str | Path | None) -> Path:
    """Resolve the bundled asset, an exported directory or a metadata filename."""
    path = lead_fc_dir() if value is None or str(value) == "auto" else Path(value)
    return path / "lead_fc.json" if path.is_dir() else path


def read_device_structure(geometry: Path):
    elements, positions, lattice = [], [], []
    for line in geometry.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if parts[:1] == ["atom"]:
            elements.append(parts[4])
            positions.append([float(v) for v in parts[1:4]])
        elif parts[:1] == ["lattice_vector"]:
            lattice.append([float(v) for v in parts[1:4]])
    return elements, np.asarray(positions), lattice


def lead_boundary(lead, meta: dict, elements: list[str], lattice, cutoff):
    """Validate the bulk asset and return (outer, principal) for each electrode."""
    per = lead.n_atoms_per_layer
    if (lead.layers != 2 or min(lead.in_plane) < 1 or per != np.prod(lead.in_plane)
            or not np.isfinite([lead.a_lattice_A, lead.fc_cutoff_A]).all()
            or min(lead.a_lattice_A, lead.fc_cutoff_A) <= 0):
        raise ValueError("lead FC 资产须含两个完整原子层、有限正晶格常数及截断半径")
    if cutoff is not None and not np.isclose(cutoff, lead.fc_cutoff_A, rtol=0, atol=1.e-6):
        raise ValueError(f"thermal.fc.cutoff={cutoff} Å 与资产截断 {lead.fc_cutoff_A} Å 不符")

    spec = meta.get("spec") or {}
    if ("element" in spec and spec["element"] != lead.element
            or "in_plane" in spec and tuple(spec["in_plane"]) != lead.in_plane
            or "a_lattice_A" in spec and not np.isclose(
                spec["a_lattice_A"], lead.a_lattice_A, rtol=0, atol=1.e-6)):
        raise ValueError("lead FC 的元素、面内尺寸或晶格常数与器件规格不符")
    expected_cell = fcc111_in_plane_vectors(lead.a_lattice_A, lead.in_plane)
    for cell in (meta.get("lattice"), lattice):
        if cell is not None and len(cell):
            vectors = np.asarray(cell, dtype=float)
            if vectors.shape != (3, 3) or not np.allclose(vectors[:2], expected_cell,
                                                          atol=2.e-6, rtol=0):
                raise ValueError("lead FC 的面内超胞晶格矢量与器件不符")

    layers, sides = meta["layer_index"], meta["side"]
    n = meta["n_atoms"]
    indices = meta["lead_indices"]
    if (len(layers) != n or len(sides) != n or len(elements) != n
            or len(set(indices)) != len(indices)
            or any(i < 0 or i >= n or sides[i] not in ("left", "right")
                   or elements[i] != lead.element for i in indices)):
        raise ValueError("器件电极原子编号、元素或左右分区与 lead FC 不符")
    boundaries = []
    for side in ("left", "right"):
        frozen = sorted(i for i in indices if sides[i] == side)
        levels = sorted({layers[i] for i in frozen})
        if len(levels) < 2 or levels != list(range(len(levels))):
            raise ValueError(f"{side} 侧须有至少两个连续冻结层")
        if ("electrode_layers" in spec and "device_layers" in spec
                and len(levels) != spec["electrode_layers"] - spec["device_layers"]):
            raise ValueError(f"{side} 侧冻结层数与器件规格不符")
        # Atom IDs follow the generated in-plane i,j site order. build_device
        # advances the same unwrapped ABC shift from every layer to the next.
        pair = [[i for i in frozen if layers[i] == level] for level in levels[-2:]]
        if any(len(group) != per for group in pair):
            raise ValueError(f"{side} 侧主层或外邻原子数与 lead FC 不符")
        boundaries.append(pair)
    return boundaries


def lead_fc_info(directory: str | Path | None = None) -> dict:
    """读 ``lead_fc.json`` 并**重新校验 sha256**，返回元数据。

    校验放在这里而不是只信任 json 里的字段：力常数被截断/被 git 的 CRLF
    转换动过时，只有实算哈希才能发现。
    """
    meta_path = resolve_lead_fc_path(directory)
    lead = load_lead_fc(meta_path)
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    info = dict(meta)
    info["sha256_actual"] = lead.sha256
    info["path"] = str(meta_path.parent / meta["force_constants_file"])
    return info


def export_lead_fc(target: str | Path, source: str | Path | None = None) -> list[Path]:
    """仅导出通过校验的标准文件对；拒绝覆盖已有文件。"""
    meta = resolve_lead_fc_path(source)
    info = lead_fc_info(meta)
    if info["force_constants_file"] != "lead_fc.npy":
        raise ValueError("导出要求标准文件名 lead_fc.npy")
    target = Path(target)
    target.mkdir(parents=True, exist_ok=True)
    written = [target / "lead_fc.npy", target / "lead_fc.json"]
    if any(p.exists() or p.is_symlink() for p in written):
        raise FileExistsError("目标已存在，请指定空目录")
    for src, dst in zip((Path(info["path"]), meta), written):
        with src.open("rb") as reader, dst.open("xb") as writer:
            shutil.copyfileobj(reader, writer)
    if lead_fc_info(target)["sha256_actual"] != info["sha256_actual"]:
        raise ValueError("导出前后摘要不一致")
    return written


def describe_lines(directory: str | Path | None = None) -> list[str]:
    """``smj lead-fc --show`` 的人类可读输出。"""
    info = lead_fc_info(directory)
    in_plane = info.get("in_plane") or [0, 0]
    layers = int(info.get("layers", 0))
    per_layer = int(info.get("n_atoms_per_layer", 0))
    return [
        "电极力常数资产：%s" % info["path"],
        "  元素/晶格常数：%s / %.6f Å"
        % (info.get("element", "?"), float(info.get("a_lattice_A", 0.0))),
        "  面内胞：%d×%d（每层 %d 个原子）" % (in_plane[0], in_plane[1], per_layer),
        "  层数：%d（%d 个原子，decimation 用前两个主层）" % (layers, layers * per_layer),
        "  力常数截断：%.1f Å" % float(info.get("fc_cutoff_A", 0.0)),
        "  sha256：%s" % str(info.get("sha256", ""))[:16],
        "  来源：%s" % str(info.get("source", "")),
    ]
