"""参数分类表（C11）：把 ``smj.yaml`` 的每个键归入三类。

分类口径（``docs/credibility-devplan-2026-12-09.md`` C11/C12）：

- ``scannable``：数值/收敛旋钮，可以进敏感性扫描；改变它不应改变物理模型。
- ``frozen_with_source``：有物理或实验依据、或属于生产协议，**不得**当敏感性
  扫描轴；要改先讲清理由并取得用户明确同意（AGENTS.md 的"对照类"规则）。
- ``model_constant``：元素/数学常数，不是可调参数。

这张表是 C12 ``smj sensitivity plan`` 的守门人：只接受 ``scannable`` 轴。
它是代码而不是文档：键集合必须与 ``smj.config.known_keys()`` 完全一致，
缺失/多余由 ``tests/test_parameter_classes.py`` 拦住；文档由
``scripts/gen_parameter_classes.py`` 从本表生成，不手写。
"""
from __future__ import annotations

from dataclasses import dataclass

from .config import RunConfig, RunInfo, known_keys

SCANNABLE = "scannable"
FROZEN_WITH_SOURCE = "frozen_with_source"
MODEL_CONSTANT = "model_constant"
CLASSES = (SCANNABLE, FROZEN_WITH_SOURCE, MODEL_CONSTANT)


@dataclass(frozen=True)
class ParameterInfo:
    """一个配置键的分类与依据。"""

    key: str
    kind: str
    source: str = ""
    scan: str = ""
    note: str = ""


#: 生产默认与共同依据的简称，避免 89 条里抄同一句话。
_METHOD = "smj-toolkit DFT 方法说明 v1.2（生产默认，见 docs/README.md）"
_AGENTS = "AGENTS.md（只跑用户点名的 protocol；对照类需明确同意）"
_CRITERIA = "docs/criteria-source-research.md"
_PATHS = "相对路径按 smj.yaml 所在目录解析（smj.config）"
_STRUCT = "结构体默认见 src/smj/config.py 对应 dataclass"

#: (key, kind, source, scan, note)。扫描轴只给建议档位，最终取值由用户定。
_ENTRIES: tuple[tuple[str, str, str, str, str], ...] = (
    # ---- run -----------------------------------------------------------
    ("run.name", FROZEN_WITH_SOURCE, _AGENTS + "；任务名 1–40 个 ASCII 字母/数字/连字符", "", "运行标识，不是数值参数"),
    ("run.dir", FROZEN_WITH_SOURCE, "smj run 状态机（src/smj/run_cli.py）", "", "运行目录，由 CLI 创建"),
    ("run.mode", FROZEN_WITH_SOURCE, "docs/dev-plan-near-term.md P3-2：0.4.0 起不再自动降级", "", "local / slurm-ssh 单模式"),
    ("run.clean", FROZEN_WITH_SOURCE, "运行目录清理策略", "", ""),
    ("run.keep_going", FROZEN_WITH_SOURCE, "阶段失败后的续跑策略", "", ""),
    # ---- molecule ------------------------------------------------------
    ("molecule.xyz", FROZEN_WITH_SOURCE, "用户点名的分子结构", "", "不存在时由 SMILES/内置结构构建"),
    ("molecule.method", FROZEN_WITH_SOURCE, "仅 opt_engine=gaussian（兼容旧 run）；默认 b3lyp", "", "Gaussian 路由方法"),
    ("molecule.basis", FROZEN_WITH_SOURCE, "仅 opt_engine=gaussian（兼容旧 run）；默认 6-31g(d)", "", "Gaussian 基组"),
    ("molecule.basis_file", FROZEN_WITH_SOURCE, _METHOD + "；自定义基组文件", "", ""),
    ("molecule.charge", FROZEN_WITH_SOURCE, "用户点名的电荷态", "", "改变它就不是同一个体系"),
    ("molecule.multiplicity", FROZEN_WITH_SOURCE, "用户点名的自旋态", "", "自旋态是物理输入，不是数值旋钮"),
    ("molecule.broken_symmetry", FROZEN_WITH_SOURCE, "自旋对称性破缺是物理设置", "", ""),
    ("molecule.fixed_spin_moment", FROZEN_WITH_SOURCE, "固定自旋矩是物理约束", "", ""),
    ("molecule.initial_moments", FROZEN_WITH_SOURCE, "初始磁矩是物理初值", "", ""),
    ("molecule.family", FROZEN_WITH_SOURCE, "分子族标签（影响判断阈值档位）", "", ""),
    ("molecule.freq", FROZEN_WITH_SOURCE, "是否做频率计算（任务选择）", "", ""),
    ("molecule.stable_check", FROZEN_WITH_SOURCE, "稳定性检查（任务选择）", "", ""),
    ("molecule.route_extra", FROZEN_WITH_SOURCE, "额外路由字符串（用户指定）", "", ""),
    ("molecule.opt_engine", FROZEN_WITH_SOURCE, _METHOD, "", ""),
    ("molecule.opt_functional", FROZEN_WITH_SOURCE, _METHOD, "", ""),
    ("molecule.opt_basis", FROZEN_WITH_SOURCE, _METHOD, "", ""),
    ("molecule.opt_force_threshold", SCANNABLE, "relax_geometry 的力判据（仅 opt_engine=aims）", "5.e-2,2.e-2,1.e-2", "FHI-aims 口径是最大力分量，单位 eV/Å"),
    # ---- electrode -----------------------------------------------------
    ("electrode.element", FROZEN_WITH_SOURCE, "Au(111) 电极生产默认；其他金属未验证", "", ""),
    ("electrode.a_lattice", MODEL_CONSTANT, "Au 晶格常数 4.078 Å（CRC/固体物理常数）", "", "默认 None 表示按元素查表，不手填"),
    ("electrode.source", FROZEN_WITH_SOURCE, "电极来源：内置库簇 vs 本地构建", "", ""),
    ("electrode.library_cluster", FROZEN_WITH_SOURCE, "内置库簇路径（生产默认 37 原子）", "", ""),
    ("electrode.library_dir", FROZEN_WITH_SOURCE, "库簇根目录（安装资源）", "", ""),
    ("electrode.nlayers", SCANNABLE, "docs/credibility-devplan-2026-12-09.md R2/T5：电极厚度收敛", "3,4,5,7", "物理收敛轴；RSS 差值不是数值噪声，C13 需单独裁决"),
    ("electrode.relax", FROZEN_WITH_SOURCE, "是否弛豫电极（任务选择）", "", ""),
    ("electrode.relax_freeze", FROZEN_WITH_SOURCE, "弛豫冻结层策略", "", ""),
    ("electrode.relax_force_threshold", SCANNABLE, "电极弛豫力判据", "5.e-2,3.e-2,2.e-2", "单位 eV/Å"),
    ("electrode.tip_direction", FROZEN_WITH_SOURCE, _AGENTS + "；生产默认 open_face", "", "pinned/lone_pair 是协议变体"),
    ("electrode.anchor_au_s_target", FROZEN_WITH_SOURCE, _AGENTS + "；生产默认 None", "", "锚定是协议变体"),
    ("electrode.left_anchor", FROZEN_WITH_SOURCE, _METHOD + "；锚定化学（S）", "", ""),
    ("electrode.right_anchor", FROZEN_WITH_SOURCE, _METHOD + "；锚定化学（S）", "", ""),
    ("electrode.au_tip_distance", FROZEN_WITH_SOURCE, _METHOD + "；接触几何", "", "几何协议，不是数值旋钮"),
    ("electrode.pin_contact", FROZEN_WITH_SOURCE, _AGENTS + "；生产默认 false", "", "钉扎接触是协议变体"),
    ("electrode.strip_thiol_h", FROZEN_WITH_SOURCE, _METHOD, "", ""),
    ("electrode.vdw", FROZEN_WITH_SOURCE, _METHOD, "", ""),
    ("electrode.au_per_electrode", SCANNABLE, "docs/credibility-devplan-2026-12-09.md R2/T5：37→60 原子", "30,37,60", "物理收敛轴；库簇默认 37 原子"),
    # ---- transport -----------------------------------------------------
    ("transport.backend", FROZEN_WITH_SOURCE, "生产默认 aitranss；transiesta 未闭环（ROADMAP P1）", "", ""),
    ("transport.temperature", FROZEN_WITH_SOURCE, "300 K 实验温度", "", "温度是实验条件，不是数值旋钮"),
    ("transport.energy_window", SCANNABLE, "能量网格收敛（方法说明）", "[-1.0,0.005,1.0],[-2.0,0.005,2.0]", "三元组 [起点,步长,终点]，eV 相对 E_F"),
    ("transport.energy_window_unit", FROZEN_WITH_SOURCE, "eV 相对 E_F 口径（0.3.1 起）", "", "旧 Ha 绝对口径仅兼容读"),
    ("transport.ener", FROZEN_WITH_SOURCE, "旧配置别名；新配置用 energy_window", "", ""),
    ("transport.estep", FROZEN_WITH_SOURCE, "旧配置别名；新配置用 energy_window", "", ""),
    ("transport.eend", FROZEN_WITH_SOURCE, "旧配置别名；新配置用 energy_window", "", ""),
    ("transport.require_te_out", FROZEN_WITH_SOURCE, "产物完整性检查", "", "缺 T(E) 即失败"),
    ("transport.allow_single_channel", FROZEN_WITH_SOURCE, "单通道默认拒绝（物理保护）", "", ""),
    ("transport.extra_outputs", FROZEN_WITH_SOURCE, "附加产物配置", "", ""),
    ("transport.occupation_width", SCANNABLE, "占据展宽收敛", "0.005,0.01,0.02", "eV；默认 0.01"),
    ("transport.charge_mix_param", SCANNABLE, "SCF 混合参数收敛", "0.1,0.2,0.3", ""),
    ("transport.n_max_pulay", SCANNABLE, "SCF Pulay 步数收敛", "5,10,20", ""),
    # ---- thermal -------------------------------------------------------
    ("thermal.temperature", FROZEN_WITH_SOURCE, "300 K 实验温度", "", "用户键名 temperature；dataclass 字段 temperature_K"),
    ("thermal.enabled", FROZEN_WITH_SOURCE, "是否做热学（任务选择）", "", ""),
    ("thermal.electrode", FROZEN_WITH_SOURCE, _STRUCT, "", "电极热学设置"),
    ("thermal.fc", FROZEN_WITH_SOURCE, _STRUCT, "", "力常数设置"),
    ("thermal.lead_fc", FROZEN_WITH_SOURCE, "电极力常数来源（auto）", "", ""),
    ("thermal.negf", FROZEN_WITH_SOURCE, _STRUCT, "", "NEGF 热学设置"),
    # ---- cluster（远程调度/路径） --------------------------------------
    ("cluster.host", FROZEN_WITH_SOURCE, "集群登录主机（用户指定）", "", ""),
    ("cluster.user", FROZEN_WITH_SOURCE, "集群账号（用户指定）", "", ""),
    ("cluster.port", FROZEN_WITH_SOURCE, "SSH 端口（用户指定）", "", ""),
    ("cluster.key", FROZEN_WITH_SOURCE, "SSH 私钥位置（用户指定）", "", ""),
    ("cluster.remote_root", FROZEN_WITH_SOURCE, _AGENTS + "：$HOME/smj-runs/<run.name>/<阶段>", "", ""),
    ("cluster.partition", FROZEN_WITH_SOURCE, "集群分区（用户指定）", "", ""),
    ("cluster.qos", FROZEN_WITH_SOURCE, "QOS（用户指定）", "", ""),
    ("cluster.account", FROZEN_WITH_SOURCE, "计费账号（用户指定）", "", ""),
    ("cluster.time_limit", FROZEN_WITH_SOURCE, "作业时限（用户指定）", "", ""),
    ("cluster.ntasks", FROZEN_WITH_SOURCE, "MPI 进程数（估计值，非收敛旋钮）", "", ""),
    ("cluster.mem", FROZEN_WITH_SOURCE, "内存申请（估计值）", "", ""),
    ("cluster.gres", FROZEN_WITH_SOURCE, "通用资源申请（估计值）", "", ""),
    ("cluster.env", FROZEN_WITH_SOURCE, "作业环境变量", "", ""),
    ("cluster.poll_seconds", FROZEN_WITH_SOURCE, "轮询间隔（调度参数）", "", ""),
    ("cluster.timeout_hours", FROZEN_WITH_SOURCE, "等待超时（调度参数）", "", ""),
    ("cluster.species_dir", FROZEN_WITH_SOURCE, "基组档位是路径（src/smj/scan.py docstring）", "", "改它会改可观测值，不是数值噪声"),
    # ---- paths / provenance / review ----------------------------------
    ("paths.species_defaults", FROZEN_WITH_SOURCE, _PATHS + "；基组档位是路径", "", "species_dir 的正式键"),
    ("paths.species_dir", FROZEN_WITH_SOURCE, _PATHS + "；species_defaults 的兼容别名", "", ""),
    ("paths.templates", FROZEN_WITH_SOURCE, _PATHS, "", ""),
    ("provenance.max_hash_bytes", FROZEN_WITH_SOURCE, "大文件跳过 sha256 的阈值（字节）", "", ""),
    ("review.a2_deviation", FROZEN_WITH_SOURCE, _CRITERIA, "", "判定阈值"),
    ("review.accept_deviation", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.auto_connection_check", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.auto_surface_check", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.connection_check", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.connection_check_deviation", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.require_a2", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.require_two_sides", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.surface_check", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
    ("review.surface_check_deviation", FROZEN_WITH_SOURCE, _CRITERIA, "", ""),
)

PARAMETERS: dict[str, ParameterInfo] = {
    key: ParameterInfo(key, kind, source, scan, note)
    for key, kind, source, scan, note in _ENTRIES
}


def check_registry() -> list[str]:
    """返回问题清单；空列表表示登记表与配置字段表完全一致。"""
    problems: list[str] = []
    expected = {f"{section}.{leaf}"
                for section, leaves in known_keys().items()
                for leaf in leaves}
    missing = sorted(expected - set(PARAMETERS))
    extra = sorted(set(PARAMETERS) - expected)
    if missing:
        problems.append("未分类的配置键: %s" % ", ".join(missing))
    if extra:
        problems.append("分类表里多出配置表没有的键: %s" % ", ".join(extra))
    for info in PARAMETERS.values():
        if info.kind not in CLASSES:
            problems.append("%s 的类别 %r 不合法" % (info.key, info.kind))
        if info.kind == FROZEN_WITH_SOURCE and not info.source:
            problems.append("%s 是 frozen_with_source 却没有依据" % info.key)
        if info.kind == SCANNABLE and not info.scan:
            problems.append("%s 是 scannable 却没有建议档位" % info.key)
    return problems


def default_text(key: str) -> str:
    """按当前 ``RunConfig`` 默认值渲染；结构体只显示"结构体"。

    默认值不抄到登记表里，避免两份真相漂移；无法从 dataclass 读出的键返回
    ``"（见 config.py）"``。
    """
    section, _, leaf = key.partition(".")
    if key == "run.name":
        return "（必填）"
    if key == "electrode.a_lattice":
        return "None（按元素查表，Au≈4.078 Å）"
    try:
        config = RunConfig(run=RunInfo(name="parameter-classes"))
    except Exception:  # pragma: no cover - 默认值不应让文档生成失败
        return "（见 config.py）"
    if key == "paths.species_dir":
        value = config.paths.species_defaults
    elif section == "thermal" and leaf == "temperature":
        value = config.thermal.temperature_K
    else:
        node = getattr(config, section, None)
        if node is None:
            return "（见 config.py）"
        value = getattr(node, leaf, None)
    if isinstance(value, (list, tuple)):
        return repr(value)
    if hasattr(value, "__dataclass_fields__"):
        return "结构体（见 config.py）"
    if value is None:
        return "None"
    return repr(value)
