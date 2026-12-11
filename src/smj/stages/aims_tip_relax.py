"""aims_tip_relax：opt.xyz → 加两个电极金属 tip（默认 Au）→ FHI-aims BFGS 弛豫（远端阶段）。

prepare 只写 ``geometry.in``（初始几何 + 两枚 tip）、``control.in``、
``sub_aims.sh``；BFGS 结束后 FHI-aims 自己写出 ``geometry.in.next_step``。
collect 量**弛豫后**的接触键长，避免"目标 2.40 Å"停留在写输入那一刻。
tip 元素随 ``electrode.element``（Au/Ag/Cu/…）变化，默认 Au 时逐字节不变。
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from ..junction.geometry import dot, norm, read_aims_geometry, read_xyz, sub, unit
from ..junction.inputs import make_tip_relax_input, measure_au_s_bonds
from ..errors import StageBlocked, StageError
from ..provenance import aims_version_warning, parse_aims_versions, record_observed_software
from ..spin import (DEFAULT_INITIAL_MOMENT, describe_spin_constraint, insert_control_lines,
                    map_molecule_moments, record_initial_charge, record_junction_spin,
                    spin_control_lines, spin_state, write_initial_charges, write_initial_moments)
from ..structure_archive import safe_archive
from ._aims_log import describe, relax_status
from ._helpers import (est_record, resolve_anchor_indices,
                       resolve_geometry_anchor_indices, submit_command, vdw_mode)
from .base import Collected, Prepared, Stage, register


@register
class AimsTipRelaxStage(Stage):
    name = "aims_tip_relax"
    depends = ("molecule_opt",)
    script = "sub_aims.sh"
    input_hint = "消费 molecule_opt/opt.xyz"
    outputs = ("geometry.in.next_step",)

    # -- prepare ----------------------------------------------------------- #
    def prepare(self, ctx, stage_dir: Path) -> Prepared:
        stage_dir = Path(stage_dir)
        # tip 弛豫使用结的共线自旋设置与所选净磁矩约束。
        state = spin_state(ctx.config)
        # --geometry 允许跳过 molecule_opt，直接把已优化分子结构喂给本阶段。
        xyz = ctx.upstream(self.name, "opt.xyz", override=ctx.override_path("geometry"))
        species = self._species_dir(ctx)
        electrode = ctx.config.electrode
        left, right = resolve_anchor_indices(
            xyz, electrode.left_anchor, electrode.right_anchor, stage=self.name)
        left_dir, right_dir = self._tip_directions(xyz, left, right,
                                                   getattr(electrode, "tip_direction", "open_face"))
        natoms = self.count_xyz_atoms(xyz) + 2
        estimate = ctx.estimate(self.name, natoms)
        env = ctx.stage_env(self.name, estimate)
        written = make_tip_relax_input(
            xyz, stage_dir,
            left_anchor=left, right_anchor=right,
            au_tip_distance=electrode.au_tip_distance,
            left_direction=left_dir, right_direction=right_dir,
            species_dir=species, env=env,
            spin=state.spin, charge=float(state.charge),
            strip_thiol_h=electrode.strip_thiol_h,
            anchor_au_s_target=electrode.anchor_au_s_target,
            pin_contact=electrode.pin_contact,
            vdw=vdw_mode(electrode.vdw),
            tip_element=electrode.element,
        )
        summary = written["summary"]
        control = Path(written["control"])
        geometry = Path(written["geometry"])
        # 初始磁矩：molecule.initial_moments 是分子坐标系的 1-based 序号；tips 追加在
        # 分子之后，去质子只会删掉锚定 S–H 的氢，所以映射 = 减掉前面被删的氢。
        molecule = getattr(ctx.config, "molecule", None)
        moments = dict(getattr(molecule, "initial_moments", None) or {})
        default_moment: float | None = DEFAULT_INITIAL_MOMENT
        written_moments: dict[int, float] = {}
        if moments:
            if not state.open_shell:
                raise StageError(
                    "molecule.initial_moments 只在开壳层下有效：请设 multiplicity>1，"
                    "或 molecule.broken_symmetry=true（M=1 的 BS 单重态）")
            strip_info = summary.get("strip_thiol_h") or {}
            removed = (strip_info.get("removed_h_indices") or []
                       if isinstance(strip_info, dict) else [])
            try:
                mapped = map_molecule_moments(
                    moments, removed, molecule_atoms=natoms - 2)
                written_moments = write_initial_moments(geometry, mapped)
            except ValueError as exc:
                raise StageError("aims_tip_relax 写初始磁矩失败: %s" % exc) from exc
            default_moment = None
        # relax 模板只有 spin_moment_line 占位（make_tip_relax_input 没传），
        # fixed_spin_moment / default_initial_moment 在这里补。
        inserted = insert_control_lines(
            control, spin_control_lines(state, with_fixed_spin_moment=True,
                                        default_initial_moment=default_moment))
        if inserted or written_moments:
            record_junction_spin(stage_dir / "input_summary.json", state,
                                 default_initial_moment=default_moment,
                                 initial_moments=written_moments)
        if state.charge:
            per_atom = write_initial_charges(
                Path(written["geometry"]), float(state.charge))
            if per_atom is not None:
                record_initial_charge(
                    stage_dir / "input_summary.json", float(state.charge), per_atom)
        element = electrode.element
        anchor_element = summary.get("anchor_element") or electrode.left_anchor
        notes = [
            "%d 原子（分子 %d + 2 %s tip），锚定原子 %d/%d（%s）"
            % (natoms, natoms - 2, element, summary.get("left_anchor"),
               summary.get("right_anchor"), electrode.left_anchor),
            "tip 全原子弛豫（pin_contact=%s，direction=%s），%s–%s 初始放置距离 %s Å，species 目录 %s"
            % (summary.get("contact_pinned"),
               getattr(electrode, "tip_direction", "open_face"),
               element, anchor_element,
               summary.get("placement_distance_A"), species),
            "prepare 只写输入与作业脚本，未提交任何远端命令",
        ]
        strip = summary.get("strip_thiol_h") or {}
        removed = int(strip.get("removed") or 0) if isinstance(strip, dict) else 0
        if removed:
            notes.append("去质子：移除 %d 个 %s–H 氢（原几何存档 opt_neutral.xyz）"
                         % (removed, anchor_element))
        elif electrode.strip_thiol_h is None and anchor_element != "S":
            notes.append("锚定原子 %s 非 S：strip_thiol_h=null 默认保留 H"
                         "（确需去质子请设 strip_thiol_h: true）" % anchor_element)
        if state.open_shell:
            constraint = describe_spin_constraint(
                state.fixed_spin_moment if state.fix_spin_moment else None)
            guess = ("default_initial_moment %g" % default_moment
                     if default_moment is not None else "per-atom initial_moment")
            notes.append("开壳层结：control.in 写 spin collinear + %s + %s（初猜）"
                         % (constraint, guess))
        if written_moments:
            notes.append(
                "初始磁矩（分子坐标系 %s）→ 结几何 1-based %s：%s"
                % (sorted(moments), sorted(written_moments),
                   "、".join("原子 %d=%.3g μB" % (index, value)
                            for index, value in written_moments.items())))
        if state.charge:
            notes.append(
                "电荷 %+d：geometry.in 已按原子数均分写 per-atom initial_charge"
                "（合计 = charge，满足 FHI-aims 一致性检查；初始电荷分布交给 "
                "SCF 自洽）" % state.charge)
        ctx.log("aims_tip_relax: 已写 geometry.in（%d 原子）" % natoms)
        # 2026-11-22 复审 P2: 结构检查点 xyz（人读文件，供 review 消费）。只写文件、
        # 不阻断流水线；独立包不提供签署命令，确认状态不进入机械判据。几何内容
        # 异常（例如测试里只有占位行）时降级成 note，而不是让 prepare 失败。
        from smj.junction.review import write_review_xyz
        try:
            checkpoint = write_review_xyz(stage_dir, "tips", stage=self.name)
        except (OSError, ValueError) as exc:
            notes.append("结构检查点未写出（不影响本阶段）: %s" % exc)
        else:
            notes.append("结构检查点已写出: %s（%d 原子；smj review 会提示是否已确认）"
                         % (checkpoint["path"], checkpoint["atoms"]))
        return self.prepared(
            ctx, stage_dir,
            inputs=[Path(written["geometry"]), Path(written["control"]),
                    Path(written["submit_script"]), stage_dir / "input_summary.json"],
            resources=est_record(estimate),
            notes=notes,
            commands=submit_command(self.script),
        )

    # -- tip 方向 ---------------------------------------------------------- #
    @staticmethod
    def _tip_directions(xyz, left: int, right: int, mode: str):
        """按 ``electrode.tip_direction`` 给出两枚 tip 的外推方向。

        ``open_face``（默认）逐锚把 tip 放在锚原子烷基取代基（S–CH3/S–CH2R 的
        甲基碳）的**反面**——也就是分子核心平面法向里没有取代基的一侧。两个锚的
        取代基若在同一侧（syn 构象的两个 SMe 都朝下），两个 tip 自然落在同一侧；
        取代基分居两侧（anti）时自然分居两侧。判不出开口面（无烷基取代基、取代基
        几乎躺在核心平面里、分子非平面）时**逐锚**返回 None，由 ``add_tip_au``
        回退到 axis 外推——不会把金属强行压进甲基。

        ``axis`` 返回 (None, None) —— 交给 ``add_tip_au`` 沿两锚原子连线外推，
        与旧行为逐字节一致。``lone_pair`` 返回锚原子孤对方向的单位向量（以 S 为例：
        C–S–C 角平分线的反向），用于 S···S 连线与 S–C 键近共线的间位取代分子。

        ``sandwich`` 返回分子核心平面法向的正/反两向：left 沿 +n、right 沿 −n，
        两枚 tip 分居分子平面两侧，用于显式构造两侧（垂直）分子结的起始几何。
        法向的符号按最大分量取正定死，保证同一几何每次得到同样的放置。
        """
        if mode == "axis":
            return None, None
        atoms = read_xyz(xyz)
        if mode == "open_face":
            return _open_face_directions(atoms, left, right)
        if mode == "sandwich":
            normal = _core_plane_normal(atoms)
            if normal is None:
                raise StageError(
                    "tip_direction=sandwich 判不出分子核心平面（重原子过少或近共线），"
                    "请改用 axis 或 lone_pair")
            big = max(range(3), key=lambda i: abs(normal[i]))
            sign = 1.0 if normal[big] >= 0 else -1.0
            n = (sign * normal[0], sign * normal[1], sign * normal[2])
            return n, (-n[0], -n[1], -n[2])
        if mode != "lone_pair":
            raise StageError("未知的 electrode.tip_direction: %r" % (mode,))
        out = []
        for label, idx in (("left", int(left)), ("right", int(right))):
            anchor = atoms[idx - 1]
            ax, ay, az = anchor.coord()
            nbrs = [a for j, a in enumerate(atoms)
                    if j != idx - 1
                    and ((a.coord()[0] - ax) ** 2 + (a.coord()[1] - ay) ** 2
                         + (a.coord()[2] - az) ** 2) ** 0.5 < 1.95]
            if len(nbrs) != 2:
                raise StageError(
                    "tip_direction=lone_pair 需要锚定原子恰有 2 个近邻（C–S–C），"
                    "%s 锚定原子 %d 实得 %d 个" % (label, idx, len(nbrs)))
            (x1, y1, z1), (x2, y2, z2) = nbrs[0].coord(), nbrs[1].coord()
            vx, vy, vz = 2.0 * ax - x1 - x2, 2.0 * ay - y1 - y2, 2.0 * az - z1 - z2
            length = (vx * vx + vy * vy + vz * vz) ** 0.5
            if length < 1e-6:
                raise StageError("tip_direction=lone_pair: %s 锚定原子的孤对方向退化" % label)
            out.append((vx / length, vy / length, vz / length))
        return out[0], out[1]


    # -- collect ----------------------------------------------------------- #
    def collect(self, ctx, stage_dir: Path) -> Collected:
        stage_dir = Path(stage_dir)
        # 2026-11-20 复核 P1-3：先验收弛豫收敛，再谈"弛豫后的键长"。
        # 不读日志时，未收敛的 next_step 会被当成弛豫结果直接送去建电极。
        status = relax_status(stage_dir / "aims.out")
        if status is None:
            raise StageError(
                "aims_tip_relax 缺少 aims.out：无法验收弛豫是否收敛，拒绝采集（%s）。"
                "若日志未回取，请先回取 aims.out 再 collect。" % stage_dir)
        if not status["converged"]:
            raise StageError(
                "aims_tip_relax 未收敛，拒绝采集：%s（日志 %s）。接触几何不是弛豫结果，"
                "不能用于建电极；请调整弛豫步数/收敛阈值后重跑。"
                % (describe(status), status["path"]))
        next_step = stage_dir / "geometry.in.next_step"
        if not next_step.is_file():
            raise StageError(
                "aims_tip_relax 日志显示已收敛，但缺少 geometry.in.next_step：产物不完整"
                "（可能只回取了日志），请重新回取或重跑")
        geometry, source = next_step, "geometry.in.next_step"
        left, right = self._anchors(ctx, stage_dir, geometry)
        summary = self._input_summary(stage_dir)
        tip_element = summary.get("tip_element") or ctx.config.electrode.element
        anchor_element = summary.get("anchor_element") or "S"
        try:
            distances = measure_au_s_bonds(geometry, left, right)
        except ValueError as exc:
            raise StageError("aims_tip_relax 无法量弛豫后的 %s–%s 键长: %s"
                             % (tip_element, anchor_element, exc)) from exc
        target = summary.get("anchor_au_s_target")
        # 接触侧检查（2026-12-10，用户 m01246）：两枚 tip 的“锚->tip”键同向 = 两个
        # 半无限电极落在分子同一侧。这是接触几何事实，只记录/告警，不阻断采集——
        # syn 构象里两 SMe 同侧时，同侧就是该构象的物理结果；是否选该构象由用户决定。
        tip_sides = None
        conformer_changed = None
        before_atoms = relaxed_atoms = None
        try:
            relaxed_atoms = read_aims_geometry(geometry)
            before_atoms = read_aims_geometry(stage_dir / "geometry.in")
        except (OSError, ValueError):
            pass
        if relaxed_atoms is not None:
            tip_sides = _contact_sides(relaxed_atoms, left, right, tip_element)
            if before_atoms is not None:
                conformer_changed = _conformer_changed(
                    before_atoms, relaxed_atoms, left, right, tip_element)
        # 2026-12-09 (m02283 ④)：本阶段此前完全不记软件版本。判据虽然只看
        # marker，但"换版本后 marker 措辞变化"只能靠版本入档 + 白名单核对兜住。
        text = (stage_dir / "aims.out").read_text(encoding="utf-8", errors="replace")
        software = parse_aims_versions(text)
        if software:
            record_observed_software(ctx.layout.run_dir, self.name, software)
        marker_warning = aims_version_warning(software)
        if marker_warning:
            if software:
                software["marker_compatibility"] = "unverified"
        elif software:
            software["marker_compatibility"] = "known"
        payload = {
            "source": source,
            "atom_count": self.count_aims_atoms(geometry),
            "relaxed_au_s_A": distances,
            "left_anchor": left,
            "right_anchor": right,
            "contact_pinned": summary.get("contact_pinned"),
            "tip_element": tip_element,
            "anchor_element": anchor_element,
            "relax_converged": True,
            "relax_steps": status["steps"],
            "relax_last_marker": status["last_marker"],
            "relax_log_bytes": status["bytes"],
            "software": software or None,
        }
        if tip_sides is not None:
            payload["contact_sides"] = {
                "left": tip_sides["left"],
                "right": tip_sides["right"],
                "angle_deg": tip_sides["angle_deg"],
                "cos": tip_sides["cos"],
            }
            payload["same_face"] = tip_sides["same_face"]
        if conformer_changed is not None:
            payload["conformer_changed"] = conformer_changed
        notes: list[str] = []
        if marker_warning:
            notes.append(marker_warning)
        if tip_sides is not None and tip_sides["same_face"] is True:
            notes.append(
                "两侧 %s–%s 键同向（夹角 %.1f°）：两个半无限电极落在分子同一侧，"
                "左右夹心几何不成立；G/S 不能当两侧结的纯异构体比较"
                % (anchor_element, tip_element, tip_sides["angle_deg"]))
        elif tip_sides is not None and tip_sides["same_face"] is None:
            notes.append("两侧 %s–%s 键夹角 %.1f°：同侧/异侧无法判定"
                         % (anchor_element, tip_element, tip_sides["angle_deg"]))
        if conformer_changed is True:
            notes.append("弛豫改变了两个锚甲基的同侧/异侧关系：起始构象可能与弛豫后"
                         "几何不一致，syn/anti 标签与对照臂需复核")
        if target is not None:
            try:
                target_value = float(target)
            except (TypeError, ValueError):
                target_value = None
            if target_value is not None:
                payload["target_A"] = target_value
                payload["delta_A"] = {side: distances[side] - target_value for side in distances}
        # 未收敛的日志在上面已被拒绝，这里 source 恒为 next_step；断言式保留提示。
        if source != "geometry.in.next_step":
            notes.append("未找到 geometry.in.next_step：BFGS 未写出最终几何，按初始 geometry.in 记录")
        # 「分子 + 两枚 tip」是后续装配电极的中间结构，同样进 saved_structures，
        # 这样从优化分子到完整分子结的每一版几何都可追溯。
        notes.extend(safe_archive(
            ctx.layout.run_dir, geometry, stage=self.name, kind="molecule_tips",
            engine="aims", results={"aims_tip_relax": payload},
            fmt="aims", natoms=payload["atom_count"]))
        return self.collected(
            ctx, stage_dir, artifacts=[source],
            results={"aims_tip_relax": payload}, notes=notes,
        )

    # -- 内部 -------------------------------------------------------------- #
    def _species_dir(self, ctx) -> Path:
        species = ctx.species_dir()
        if species is None:
            raise StageBlocked(
                self.name,
                "缺少 FHI-aims species 目录：请在 smj.yaml 设 cluster.species_dir 或 paths.species_defaults")
        if not species.is_dir():
            raise StageBlocked(self.name, "FHI-aims species 目录不存在: %s" % species, [str(species)])
        return species

    @staticmethod
    def _input_summary(stage_dir: Path) -> dict:
        path = Path(stage_dir) / "input_summary.json"
        if not path.is_file():
            return {}
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {}
        return data if isinstance(data, dict) else {}

    def _anchors(self, ctx, stage_dir: Path, geometry: Path) -> tuple[int, int]:
        summary = self._input_summary(stage_dir)
        left, right = summary.get("left_anchor"), summary.get("right_anchor")
        if isinstance(left, int) and isinstance(right, int) and left and right:
            return left, right
        electrode = ctx.config.electrode
        try:
            return resolve_geometry_anchor_indices(
                geometry, electrode.left_anchor, electrode.right_anchor, stage=self.name)
        except ValueError as exc:
            raise StageError("aims_tip_relax 无法定位锚定原子: %s" % exc) from exc

# --------------------------------------------------------------------------- #
# 开口面（open_face）放置与接触侧检查
# --------------------------------------------------------------------------- #
# 判据（全部文件内可复算，不消耗机时）：
# * 核心平面 = 分子重原子（不含 H 与两枚 tip）的最小二乘平面；
# * 烷基取代基 = 锚原子的 C 近邻里 H 数 >= 2 且最多者（S–CH3 / S–CH2R）；
# * 开口面 = 核心平面法向中，取代基所在侧的**反面**；
# * 同侧判定 = 两枚 tip 的“锚->tip”单位向量夹角 < 60°（同侧）/ > 120°（异侧），
#   中间区间不判（分子非平面或 tip 方向介于两者之间时）。
_OPEN_FACE_NEIGHBOR_A = 1.95   # 锚原子共价近邻上限（与 lone_pair 同口径）
_OPEN_FACE_H = 1.15            # C–H 判键上限
_OPEN_FACE_MIN_H = 2           # 至少 2 个 H 才当作烷基取代基（CH3/CH2）
_OPEN_FACE_IN_PLANE = 0.15     # 取代基键在法向上的投影 < 15% 键长 → 无法定侧


def _distance(a, b) -> float:
    return norm(sub(a.coord(), b.coord()))


def _neighbors(atoms, index: int, cutoff: float = _OPEN_FACE_NEIGHBOR_A) -> list[int]:
    return [j for j in range(len(atoms))
            if j != index and _distance(atoms[index], atoms[j]) < cutoff]


def _hydrogen_count(atoms, index: int, cutoff: float = _OPEN_FACE_H) -> int:
    return sum(1 for j in _neighbors(atoms, index, cutoff)
               if atoms[j].element == "H")


def _alkyl_neighbor(atoms, index: int) -> int | None:
    """锚原子的烷基取代基碳（S–CH3 / S–CH2R）；判不出返回 None。"""
    best, best_h = None, 0
    for j in _neighbors(atoms, index):
        if atoms[j].element != "C":
            continue
        h = _hydrogen_count(atoms, j)
        if h >= _OPEN_FACE_MIN_H and h > best_h:
            best, best_h = j, h
    return best


def _core_plane_normal(atoms, exclude=()) -> tuple[float, float, float] | None:
    """重原子（不含 H 与 ``exclude`` 里的下标）的最小二乘平面法向；退化返回 None。"""
    import numpy as np

    coords = [a.coord() for i, a in enumerate(atoms)
              if i not in exclude and a.element != "H"]
    if len(coords) < 3:
        return None
    xyz = np.asarray(coords, dtype=float)
    try:
        _, _, vt = np.linalg.svd(xyz - xyz.mean(axis=0), full_matrices=False)
    except np.linalg.LinAlgError:  # noexcept: 退化点集没有平面
        return None
    normal = vt[-1]
    length = float(np.linalg.norm(normal))
    if length < 1e-9:
        return None
    return tuple(float(v / length) for v in normal)


def _open_face_direction(atoms, index: int, normal) -> tuple[float, float, float] | None:
    """单锚开口面方向（``index`` 为 0-based）：核心平面法向中甲基的反面。"""
    if normal is None:
        return None
    alkyl = _alkyl_neighbor(atoms, index)
    if alkyl is None:
        return None
    ax, ay, az = atoms[index].coord()
    bx, by, bz = atoms[alkyl].coord()
    vx, vy, vz = bx - ax, by - ay, bz - az
    length = (vx * vx + vy * vy + vz * vz) ** 0.5
    if length < 1e-6:
        return None
    along = vx * normal[0] + vy * normal[1] + vz * normal[2]
    if abs(along) < _OPEN_FACE_IN_PLANE * length:
        return None   # 取代基几乎躺在核心平面里：两侧同样开阔，交回 axis
    sign = -1.0 if along > 0 else 1.0
    return (sign * normal[0], sign * normal[1], sign * normal[2])


def _open_face_directions(atoms, left: int, right: int):
    """两个锚（1-based）各自的开口面方向；判不出的那侧返回 None（逐锚回退 axis）。"""
    normal = _core_plane_normal(atoms)
    dirs = [_open_face_direction(atoms, int(index) - 1, normal)
            for index in (left, right)]
    return dirs[0], dirs[1]


def _contact_sides(atoms, left: int, right: int, tip_element: str = "Au") -> dict | None:
    """两侧锚–tip 键的方向与夹角（atoms = 分子 + 两枚 tip；锚为 1-based）。

    返回 ``left``/``right`` 单位向量、夹角与 ``same_face``；不是恰好两枚 tip
    或锚下标越界时返回 None（只跳过报告，不阻断采集）。
    """
    tips = [i for i, atom in enumerate(atoms) if atom.element == tip_element]
    if len(tips) != 2:
        return None
    anchors = (int(left) - 1, int(right) - 1)
    if any(a < 0 or a >= len(atoms) or a in tips for a in anchors):
        return None
    dist = [[_distance(atoms[t], atoms[a]) for a in anchors] for t in tips]
    if dist[0][0] + dist[1][1] <= dist[0][1] + dist[1][0]:
        pair = ((tips[0], anchors[0]), (tips[1], anchors[1]))
    else:
        pair = ((tips[1], anchors[0]), (tips[0], anchors[1]))
    dirs = [unit(sub(atoms[t].coord(), atoms[a].coord())) for t, a in pair]
    cos = max(-1.0, min(1.0, dot(dirs[0], dirs[1])))
    return {
        "left": list(dirs[0]),
        "right": list(dirs[1]),
        "angle_deg": math.degrees(math.acos(cos)),
        "cos": cos,
        "same_face": True if cos > 0.5 else (False if cos < -0.5 else None),
    }


def _methyl_sides(atoms, left: int, right: int, normal) -> dict[str, int | None]:
    """每个锚（1-based）的烷基侧号：+1/-1 = 取代基在法向同侧/反侧，None = 判不出。"""
    sides: dict[str, int | None] = {}
    for label, index in (("left", int(left) - 1), ("right", int(right) - 1)):
        side = None
        if normal is not None and 0 <= index < len(atoms):
            alkyl = _alkyl_neighbor(atoms, index)
            if alkyl is not None:
                ax, ay, az = atoms[index].coord()
                bx, by, bz = atoms[alkyl].coord()
                dx, dy, dz = bx - ax, by - ay, bz - az
                length = (dx * dx + dy * dy + dz * dz) ** 0.5
                along = dx * normal[0] + dy * normal[1] + dz * normal[2]
                if length > 1e-6 and abs(along) > 0.2 * length:
                    side = 1 if along > 0 else -1
        sides[label] = side
    return sides


def _conformer_changed(before, after, left: int, right: int,
                       tip_element: str = "Au") -> bool | None:
    """弛豫前后两锚甲基的“同侧/异侧”关系是否改变。

    法向的符号是任意的（SVD 主轴），所以只比较两个锚的**关系**：关系翻转意味着
    弛豫中有一个甲基绕 S–C 转到了另一面，syn/anti 构象标签可能已不再对应弛豫后
    的几何。哪个锚翻转在对称情形下不可判定，因此只给出“改变了没有”。
    """
    tips_before = [i for i, a in enumerate(before) if a.element == tip_element]
    tips_after = [i for i, a in enumerate(after) if a.element == tip_element]
    if len(tips_before) != 2 or len(tips_after) != 2:
        return None
    normal_before = _core_plane_normal(before, exclude=set(tips_before))
    normal_after = _core_plane_normal(after, exclude=set(tips_after))
    if normal_before is None or normal_after is None:
        return None
    sides_before = _methyl_sides(before, left, right, normal_before)
    sides_after = _methyl_sides(after, left, right, normal_after)
    if None in sides_before.values() or None in sides_after.values():
        return None
    return (sides_before["left"] == sides_before["right"]) != (
        sides_after["left"] == sides_after["right"])
