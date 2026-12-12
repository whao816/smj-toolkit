"""P1-1/P1-2/P1-5 (AGD-2026-09-25-SMJ): smj 物理判据注册表与 physics_verdict。

两条铁律(承 v0.4 §0 A4 与 §2.5 断言纪律):
1. **每条 physical 判据必须带 source{doi, locator}** —— 无源判据不得作闸门;
2. **engineering 判据**(程序语义, 如左右电极不相交)不要求文献源, 但须标 kind。

P1-5 的强制由 lint_registry() + tests/test_contracts.py 的 ratchet 用例实现:
新增无源判据即失败。2026-12-12 起 KNOWN_GAPS 清零: 原先登记的三条数值约定
(te_thermal_window_coverage / te_fermi_quadrature / k_e_zt_order)按
docs/fix-plan-2026-11-20-r2.md 的先例改登记为 engineering, 不再冒充物理闸门。

判据数值来源(均已回读原文核验, 见 docs/criteria-source-research.md §2):
- Au-S 带 2.40-2.44 A: Jackson 2009 摘要 `S-Au = 2.42+-0.02 A`(Au(111)(sqrt3xsqrt3)R30-CH3S
  表面相, NIXSW+S1s PhD 实验锚点; 2.44=2.42+0.02; 旧带上端 2.49 A 无一手源, 2026-11-15 收窄)。
  Thygesen 2005 §V.2 的 d(Au-S)=2.40 A 是**采用 Stokbro 2003**("in accordance with Ref. 48")
  的模型输入, 非该文测量/计算结论。
- T(E_F)/G 理论带 0.03-0.4: **派生量, 非原文区间** —— Thygesen 2005 §V.2 只给 "around 0.1 G0"
  与 "比 Ref.48 小 4 倍、比 Ref.15 大 3 倍", [0.1/3, 0.1x4] 是文献散布包络。原文同时承认 BDT
  理论电导比实验高 2-3 个数量级, 故该带只检验"是否落在 DFT-NEGF 理论族内", 不检验"是否复现
  实验"; 2026-11-15: t_ef_magnitude 按用户规则取消(无一手区间), g_in_theory_band 降为 warn
  并标 evidence=derived(派生量不足以否证 H0)。
- 共振归因: 族表 EXPECTED_RESONANCE 给各族的预期通道(HOMO/LUMO); 未登记族按实测
  Seebeck 符号自洽归因(T(E) 与 S 是同一组数据的不同矩)。E_F 近旁 1.0 eV 内出现显著峰
  -> **需解释的物理信号**; 峰落在预期侧且 0.15-1.0 eV -> 已归因(pass)。
- 适用域(2026-10-24 第二刀): G 理论带与 seebeck_sign 同属 **Au-BDT-Au 标定域**, 故同带
  applies_to; 换分子族(如饱和烷烃二硫醇)不作闸门, 实算值仍记录(见 SYSTEM_FAMILIES)
"""
from __future__ import annotations

import json
import math
from pathlib import Path

THY = {'doi': '10.1016/j.chemphys.2005.05.032'}
JAC = {'doi': '10.1016/j.susc.2009.01.022'}
WID = {'doi': '10.1021/nl203634m'}

# 热导(声子)判据的源。2026-11-23 新增, 三条都已核到一手文献。
#   LYN: fcc-Au 声子色散(非弹性中子散射), L 点最高支 4.71 THz = 19.5 meV ——
#        这是声子带顶的唯一实验锚点; 项目里曾把德拜温度 165 K 的 14.2 meV
#        误当带顶, 两者不是一回事(见方案附录 A-7)。
#   SCH: 单通道量子热导 G_Q = pi^2 kB^2 T / 3h 的标准引用。
#   KLO: 同族工作里显式检查过"力常数无虚频"再算声子输运的做法。
LYN = {'doi': '10.1103/PhysRevB.8.3493'}
SCH = {'doi': '10.1038/35010065'}
KLO = {'doi': '10.1103/PhysRevB.96.245419'}

#: Au 声子带顶(meV)。全 BZ 最高支在 L 点, 4.71 THz = 19.5 meV。
AU_PHONON_BAND_TOP_MEV = 19.5

#: 虚频判据的噪声容限(cm^-1): 只把 < -10 cm^-1 当真实软模。
PH_IMAGINARY_TOL_CM1 = -10.0

#: Au–S 硫醇盐有源带（Å）：Jackson 2009 S–Au=2.42±0.02 Å 的一手实验锚点。
#: 2026-11-22 复审 P2：这是**判据带**的唯一来源；建结搜索用的 2.40–2.49 Å
#: 是目标带（contacts.TARGET_BAND_A），两者不得在文案里混用。
AU_S_BOND_BAND = (2.40, 2.44)

# 费米窗覆盖门限 f(E_min)-f(E_max)。0.95 ≈ E_F ± 3.66 kBT（300 K 时 ±0.095 eV）。
# 这是**数值约定**（截窗积分的有代表性程度），不是文献物理常数。2026-12-12 按
# fix-plan-2026-11-20-r2 的先例改归 engineering（不编 DOI，也不再把协议问题写成
# 物理否证）。取 0.95 而不是 0.99 的理由: 现有 52 份 run
# 全部 >=0.9999（2026-11-20 实测），0.95 只拦截真正的窄窗，且 ±3.66 kBT 已覆盖
# 费米窗 99% 以上的权重。
MIN_THERMAL_COVERAGE = 0.95

# 求积充分性门限（2026-11-21 复审 R1）。依据是 53 份真实网格的实测分布：
# 权重积分/精确覆盖的偏差 <=5.2e-8、|权重一阶矩| <=1.7e-4 kBT；而 12 点 / 0.2 eV
# 的反例是 0.577 与 1.96 kBT。取 ±5% 与 0.25 kBT，两侧都留了一个数量级以上余量，
# 历史 run 一个都不会翻转。点数/窗内最小步长只写进 detail 供诊断，不参与判定。
MIN_QUADRATURE_RATIO = 0.95
MAX_FERMI_MOMENT_KBT = 0.25

# kind: physical(物理判据, 须有源) | engineering(程序/接口语义, 免源但须标注)
# emitter: 谁在运行时发射这条判据(2026-12-09 加, 见 m02283 复核):
#   run_criteria  - evaluate_run_criteria() 逐条 _check();
#   validate      - validate.py / phonon/checks.py 的几何与声子检查发射;
#   stage_collect - 由阶段采集门硬拒(SCF 不收敛、电极分区相交), 不产 check dict;
#   manual        - 无自动发射器, 需人工评估(报告里单列"未自动判定")。
# tests/test_contracts.py 断言 24 条都有下列取值之一, CI 内 ratchet。
EMITTERS = ("run_criteria", "validate", "stage_collect", "manual")

# gate: error(阻断) | warn(告警) | info(仅报告)
CRITERIA = [
    {'emitter': 'validate', 'name': 'gaussian_no_imaginary', 'kind': 'physical', 'gate': 'error', 'implemented': True,
     'band': None, 'source': dict(THY, locator='—'),
     'note': '虚频判据源为项目既定口径(任务卡 §3); 低频噪声阈值仍无源, 见 KNOWN_GAPS'},

    {'emitter': 'validate', 'name': 'scf_converged', 'kind': 'engineering', 'gate': 'error', 'implemented': True,
     'band': None, 'source': None, 'note': 'FHI-aims 自洽收敛标记(程序语义)'},

    # 2026-11-11 本地补丁 (smj F2): 产物缺失必须是 error 级判据, 不能被"零判据"静默判过。
    {'emitter': 'run_criteria', 'name': 'te_present', 'kind': 'engineering', 'gate': 'error', 'implemented': True,
     'band': None, 'source': None,
     'note': 'transmission 产物存在性(程序语义); 缺失或不可解析时物理判据无法评估, 不得判 passed'},

    {'emitter': 'manual', 'name': 'grid_independence', 'kind': 'physical', 'gate': 'warn', 'implemented': True,
     'band': [0.01, None],
     'margin': {'mode': 'below', 'bound': 0.01, 'unit': '%'},
     'source': dict(THY, locator='—'),
     'note': '抽稀后 L0/L1/L2 相对变化 <1%(任务卡 §5.1.3); 本会话实测 <=0.09%'},

    {'emitter': 'stage_collect', 'name': 'electrodes_disjoint', 'kind': 'engineering', 'gate': 'error', 'implemented': True,
     'band': None, 'source': None,
     'note': 'aitranss 语义: 左右电极共享原子即终止(trans.f); 见 P0-4'},

    {'emitter': 'validate', 'name': 'au_s_bond', 'kind': 'physical', 'gate': 'warn', 'implemented': True,
     'band': list(AU_S_BOND_BAND),
     'margin': {'mode': 'inside', 'bounds': list(AU_S_BOND_BAND), 'unit': 'Å'},
     'source': dict(JAC, locator='摘要: Au(111)(sqrt3xsqrt3)R30-CH3S atop, '
                                                       'NIXSW+S1s PhD, S-Au=2.42+-0.02 A'),
     'note': '实验锚点 Jackson 2009 2.42+-0.02 -> 带 [2.40, 2.44](2.44=2.42+0.02; 旧上端 2.49 '
             '无一手源)。Thygesen 2005 §V.2 的 d(Au-S)=2.40 A 是**采用 Stokbro 2003** 的模型'
             '输入("in accordance with Ref. 48"), 不是该文结论。锚点为表面吸附相、非电极-分子'
             '-电极结, 故仅方向性(低配位单 Au 顶位/桥位、金字塔配位都可偏离, 偏离只提示不阻断); '
             '仅适用于 S 为锚的去质子硫醇盐；-SCH3 等硫醚的 S–Au 是配位接触，N/Se 等非 S 锚'
             '只报接触距离，均不适用'},

    {'emitter': 'run_criteria', 'name': 't_ef_resonance_attribution', 'kind': 'physical', 'gate': 'warn', 'implemented': True,
     'band': [0.15, 1.0],
     'margin': {'mode': 'inside', 'bounds': [0.15, 1.0], 'unit': 'eV'},
     'source': dict(THY, locator='§V.2: 窄峰 -1.5/-1.0 eV, 宽峰 -3.0/+2.5 eV'),
     'note': 'E_F±1.0 eV 内的显著透射峰按族归因(见 EXPECTED_RESONANCE): 无峰 -> pass; 峰落在'
             '预期通道侧且 |ΔE|∈[0.15,1.0] eV -> pass(物理信号已归因); 侧别不符/距 E_F 过近/'
             '通道未知 -> warn(需解释)。0.15 eV 下限取 PBE 半局域能级误差量级 0.1-0.3 eV'
             '(Gulyaev 2026), 不是"允许的物理共振距离"; 该文最近峰恰在 -1.0 eV(余量为 0), '
             '且 PBE 会把峰系统性推向 E_F(本管线 BDT -0.339 eV), 故不要求峰位复现文献值'},

    {'emitter': 'run_criteria', 'name': 'g_in_theory_band', 'kind': 'physical', 'gate': 'warn', 'implemented': True,
     'band': [0.03, 0.4],
     'margin': {'mode': 'inside', 'bounds': [0.03, 0.4], 'unit': 'G/G0'},
     'source': dict(THY, locator='§V.2 + Fig.10 派生: 0.1 G0 x '
                                                       '(Ref.15 的 1/3 ... Ref.48 的 4)'),
     'evidence': 'derived',
     'note': '**派生包络**(非原文区间): 0.1 G0 的 1/3-4 倍 = [0.033, 0.4]; 原文同时承认 BDT '
             '理论电导比实验高 2-3 个数量级, 故只检验"是否落在 DFT-NEGF 理论族内", 不复现实验。'
             '2026-11-15: 因派生故 gate 由 error 降为 warn(派生量不足以否证 H0)',
     # 与 seebeck_sign 同一标定域(G/G0≈T(E_F), 300 K 费米窗窄); 适用域一并声明
     'applies_to': {'families': ('Au-BDT-Au',),
                    'basis': ('0.03-0.40 G0 是 Au-BDT-Au 理论标定包络(Thygesen 2005 §V.2 的 '
                              '0.1 G0 与其 Ref.15/48 的 x3/x4 比例, 派生); 300 K 下 '
                              'G/G0≈T(E_F), 换分子族不作闸门 —— 2026-10-24 用户拍板')}},

    {'emitter': 'run_criteria', 'name': 'seebeck_sign', 'kind': 'physical', 'gate': 'error', 'implemented': True,
     'band': [0, None],
     'margin': {'mode': 'above', 'bound': 0.0, 'unit': 'µV/K'},
     'source': {'doi': '10.1126/science.1137149', 'locator': '摘要/正文'},
     'note': 'Reddy 2007 +8.7+-2.1 与 Lee 2014 +7.4+-0.5 同号为正 -> 铁律判据',
     'applies_to': {'families': ('Au-BDT-Au',),
                    'basis': ('两篇实验均为 Au-BDT-Au(Reddy 2007/Lee 2014), 正号是该族实测'
                              '性质; 换分子体系(如 2CN)不得当普适闸门 —— 2026-10-24 用户拍板'
                              '"窄口径", 2CN 记不适用而非判否')}},

    {'emitter': 'run_criteria', 'name': 'te_window_covers_efermi', 'kind': 'physical', 'gate': 'error', 'implemented': True,
     'band': None, 'source': None,
     'note': '2026-11-20 复核 P1-2: TE.dat 的 E-E_F 必须跨 0(min<=0<=max)。整窗落在 E_F '
             '一侧时费米窗权重全在同一侧, L0/L1/L2 不是 E_F 处展开, S 无物理意义 -> failed'},

    {'emitter': 'run_criteria', 'name': 'te_thermal_window_coverage', 'kind': 'engineering', 'gate': 'error', 'implemented': True,
     'band': [MIN_THERMAL_COVERAGE, 1.0],
     'margin': {'mode': 'above', 'bound': float(MIN_THERMAL_COVERAGE), 'unit': 'fraction'},
     'source': None,
     'note': '2026-11-20 复审 P1-1: 窗口跨 0 还不够 —— 覆盖权重 f(E_min)-f(E_max) 也必须 ≥0.95'
             '(≈ E_F ±3.66 kBT)。窄窗(实测 [-0.025,+0.001] eV, 覆盖 0.234)下截窗积分仍给出数, '
             '但 G 被低估(~4x)、S 的符号可被端点带偏; 这是数值约定而非物理常数。'
             '2026-12-12: 按 fix-plan-2026-11-20-r2 的先例改为 engineering(免源、不编 DOI); '
             '未过仍按"证据不足"(missing)归约 inconclusive, 不写成否证 H0'},

    {'emitter': 'run_criteria', 'name': 'te_fermi_quadrature', 'kind': 'engineering', 'gate': 'error', 'implemented': True,
     'band': [MIN_QUADRATURE_RATIO, 1.05],
     'margin': {'mode': 'inside', 'bounds': [float(MIN_QUADRATURE_RATIO), 1.05], 'unit': 'ratio'},
     'source': None,
     'note': '2026-11-21 复审 R1: 覆盖判据只看端点, 与网格密度无关。E_F 附近网格不足以'
             '分辨费米窗时, 梯形求积把权重积分低估(实测 12 点/0.2 eV 步长: 比值 0.577、'
             '一阶矩 -1.96 kBT), 常数谱也报出 S=+169 uV/K。要求 权重积分/精确覆盖 >=0.95 '
             '且 |一阶矩| <=0.25 kBT; 这是数值约定而非物理常数。'
             '2026-12-12: 按 fix-plan-2026-11-20-r2 的先例改为 engineering(免源、不编 DOI); '
             '未过仍按"证据不足"(missing)归约 inconclusive, 不写成否证 H0'},

    {'emitter': 'run_criteria', 'name': 'k_e_zt_order', 'kind': 'engineering', 'gate': 'warn', 'implemented': True,
     'band': None, 'source': None,
     'note': '2026-11-20 复核 R12: 评估器确实会 emit 该判据(κe≥0 与 ZT 量级常识), '
             '原元数据写 implemented=False 与行为不符, 已改正。κe≥0、ZT≥0 是热力学/'
             '输运量的非负一致性约定, 没有可引的一手实验; 2026-12-12 改为 engineering, '
             '不再列 KNOWN_GAPS(不把量纲自洽写成物理闸门)'},

    {'emitter': 'run_criteria', 'name': 'spin_channel_consistency', 'kind': 'engineering', 'gate': 'error',
     'implemented': True, 'band': None, 'source': None,
     'note': '2026-11-21 批 B (S2): results.json 的 spin 块必须与总输运口径自洽 —— '
             'g_over_g0_total == 0.5*(L0α+L0β)（相对 1e-9），且 '
             'S_total == (L0α·Sα+L0β·Sβ)/(L0α+L0β)（相对 1e-6）。不自洽说明'
             '分通道积分与总口径脱节，或 results.json 被改坏；这是程序语义'
             '(engineering)，说明"分通道数不可信"，不构成对 H0 的否证'},

    # ------------------------------------------------------------------
    # 2026-11-23: 热导(声子)判据。命名铁律 —— 不得叫 `ph_te_present`:
    # `te` 在本仓专指电子侧的 TE.dat(aitranss_te 阶段产物), 热导侧没有这个
    # 文件, 声子透射谱写在 thermal.json 的 spectrum(或 transmission_ph.csv)。
    # 这十条只在 thermal.json 存在时生效; 缺 thermal.json 的热导 run 由
    # review 出 unavailable, 不是 pass(方案 §11)。
    {'emitter': 'validate', 'name': 'ph_transmission_present', 'kind': 'engineering', 'gate': 'error',
     'implemented': True, 'band': None, 'source': None,
     'note': 'thermal.json 及其 spectrum 段存在且可解析(程序语义); 缺失时其余'
             '九条无法评估, 不得判 passed。刻意不含 te 字样'},

    {'emitter': 'validate', 'name': 'ph_relax_converged', 'kind': 'engineering', 'gate': 'error',
     'implemented': True, 'band': [None, 1.0e-2],
     'margin': {'mode': 'below', 'bound': 1.0e-2, 'unit': 'eV/Å'},
     'source': None,
     'note': '力常数精度的上游闸门: thermal_relax 的 max|F| <= 1e-2 eV/A, 且 '
             'control.in 里 sc_accuracy_forces 已显式设置。几何没收敛时后面 6N '
             '个位移全部白算, 不能用 scf_converged 顶替(后者只管 SCF 残差)'},

    {'emitter': 'validate', 'name': 'ph_band_top_zero', 'kind': 'physical', 'gate': 'error',
     'implemented': True, 'band': [None, 1.0e-6],
     'margin': {'mode': 'below', 'bound': 1.0e-6, 'unit': 'T_ph'},
     'source': dict(LYN, locator='fcc-Au 声子色散, L 点最高支 4.71 THz'),
     'note': 'Au 声子带顶 4.71 THz = 19.5 meV(全 BZ 最高)之上不许有透射: '
             '须有带顶以上采样，且 T_ph(hw > 带顶) ≤ 1e-6。分子内 100-400 meV 高频模在带顶之上'
             '弹性透射严格为零, 若出现非零值是电极 FC 或自能接错了(不是物理)'},

    {'emitter': 'validate', 'name': 'ph_quantum_bound', 'kind': 'physical', 'gate': 'error',
     'implemented': True, 'band': None,
     'source': dict(SCH, locator='单通道量子热导 G_Q = pi^2 kB^2 T / 3h'),
     'note': '每个传输通道最多贡献 G_Q(T)。默认三通道协议采用 G_ph ≤ 3*G_Q(T)，'
             '多模电极须根据全谱传输通道数及横向归一化选取上限。'},

    {'emitter': 'validate', 'name': 'ph_acoustic_limit', 'kind': 'physical', 'gate': 'error',
     'implemented': True, 'band': [None, 3.0],
     'margin': {'mode': 'below', 'bound': 3.0, 'unit': 'T_ph'},
     'source': dict(SCH, locator='每通道 G_Q = pi^2 kB^2 T / 3h; 线性响应'),
     'note': 'T_ph(w->0) <= 3(**k 平均口径**)。Gamma 点折叠的 3x3 超胞里三条'
             '声学支给 3, 不是 3*N_k; 若求和未除 N_k 会得 3*9=27, 这条就是'
             '抓它的。物理上限: 每个声学支在 w->0 恰好 1'},

    {'emitter': 'validate', 'name': 'ph_asr_residual', 'kind': 'engineering', 'gate': 'warn',
     'implemented': True, 'band': [None, 1.0e-3],
     'margin': {'mode': 'below', 'bound': 1.0e-3, 'unit': 'relative'},
     'source': None,
     'note': '对三个刚性平移方向，完整器件行与互易输运分区的投影前相对残差都须 ≤ 1e-3。'
             '输运分区只保留器件到主层的接触耦合。缺分区证据时标记为未定。'},

    {'emitter': 'validate', 'name': 'ph_fc_symmetry', 'kind': 'engineering', 'gate': 'warn',
     'implemented': True, 'band': [None, 5.0e-2],
     'margin': {'mode': 'below', 'bound': 5.0e-2, 'unit': 'relative'},
     'source': None,
     'note': '力常数对称性 ||K-K^T||/||K|| < 5%。中心差分与有限收敛的力应当'
             '对称; 明显不对称说明力噪声大或正负位移没配对'},

    {'emitter': 'validate', 'name': 'ph_imaginary_modes', 'kind': 'physical', 'gate': 'warn',
     'implemented': True, 'band': [PH_IMAGINARY_TOL_CM1, None],
     'source': dict(KLO, locator='声子输运前检查无虚频(同族做法)'),
     'note': '器件区动力学矩阵不得有 < -10 cm^-1 的虚频(-10 cm^-1 是数值噪声'
             '容限, 见调研报告 §6 陷阱④)。有虚频说明构型不稳, 该 run 只能'
             'inconclusive: 热导数值仍报, 但不作为定量结论'},

    {'emitter': 'validate', 'name': 'ph_lead_cell_match', 'kind': 'engineering', 'gate': 'error',
     'implemented': True, 'band': None, 'source': None,
     'note': '冻结 lead FC 的面内胞(n_atoms_per_layer/in_plane/a_lattice)必须与'
             '本次器件配置一致; 不一致时自能来自另一套几何, G_ph 无意义'},

    {'emitter': 'validate', 'name': 'ph_grid_independence', 'kind': 'engineering', 'gate': 'warn',
     'implemented': True, 'band': [0.05, None],
     'margin': {'mode': 'below', 'bound': 0.05, 'unit': 'relative'},
     'source': None,
     'note': '能量网格步长减半后 G_ph 相对变化 < 5%(声子侧对应电子链的 '
             'grid_independence)。只对同一 force_constants.npy 重算, 不重跑 DFT。'
             '(D14, 2026-11-25) 门限由 1% 重标为 5%: 本方法的被积函数在峰宽'
             '~eta 上求和, 梯形积分的求积噪声实测在 2.0%-2.5%(eta=0.05/0.1/'
             '0.2/0.3 meV 各测一遍均如此), 与 1% 门限同量级, 加密网格压不下去; '
             '真正的收敛控制量是 eta 而不是步长'},
]

# 已登记缺口(ratchet): 只允许这些无源/未实现的 physical 判据存在, 新增即 lint 失败。
# 2026-12-12 清零: 三条数值约定已改归 engineering; 今后 physical 无源即失败。
KNOWN_GAPS = frozenset()

# ---------------------------------------------------------------------------
# A (2026-10-24, 用户拍板"窄口径"): 判据**适用域**。
#
# 有源 != 普适。`seebeck_sign` 的正号来自 Au-BDT-Au 两篇实验(Reddy 2007 +8.7+-2.1 /
# Lee 2014 +7.4+-0.5), 即"该族实测符号"被当作闸门。换成 2CN(不同分子、不同输运通道),
# S<0 说明不了 H0 被否证 —— 属**判据适用性**问题而非物理错误。故带 applies_to 的判据只在
# 登记过的体系族上作闸门; 其余体系产出一条 applicable=False 的 check(仍带实算值, 便于
# 追溯), 归约时进 not_applicable_criteria, 不计入 failed/inconclusive。
#
# 方向必须 fail-safe: **未登记/未知体系一律视为适用**(见 system_family), 不能因为漏登记
# 而让某条判据悄悄失效。
# ---------------------------------------------------------------------------
SYSTEM_FAMILIES = {
    # 体系标识(TaskCard.material / validate_junction_run(system=) / fixture 的 system 字段)
    'BDT': 'Au-BDT-Au',
    '2CN': 'Au-(2CN-656-4-thiomethylphenyl)',
    # 2026-10-24 C4 真跑(TaskCard.material='c4'): 饱和烷烃二硫醇, 无芳香 π 通道,
    # T(E_F) 比 BDT 低约 60 倍 —— 显式登记族名, 让绿带判据对它记"不适用"而非"否证"。
    'C4': 'Au-C4-dithiol-Au',
    # 2026-11-10 薁(azulene)2,6-二硫醇: 非交替芳烃(5-7 并环, 永久偶极 1.03 D 沿长轴),
    # 硫醇去质子直连 Au。它既不是交替苯环的 π 通道(BDT), 也不是饱和链(C4) ——
    # T(E_F)/G 绿带与 Seebeck 正号都是 Au-BDT-Au 标定域, 对薁作闸门会把一次物理上
    # 正常的算例判成 failed。显式登记族名, 让三条判据记"不适用"而非"否证"。
    # 两个键: 'azulene' 是任务文本首 token(material 由此而来), 'AZ' 是简写。
    'AZ': 'Au-(2,6-azulenedithiol)-Au',
    'AZULENE': 'Au-(2,6-azulenedithiol)-Au',
    # 2026-11-15 4,4'-联吡啶(BPY): 锚定原子是吡啶 N(非 S), 结为
    # Au-N-(pyridine)2-N-Au, 无硫醇盐接触。T(E_F)/G 绿带(0.03–0.40 G0)与
    # Seebeck 正号都是 Au-BDT-Au 硫醇盐标定域, 对 BPY 作闸门只会把一次物理上
    # 正常的算例判成"否证 H0"。显式登记族名, 让这三条记"不适用"。
    # 实验参照: 1.3±0.1 MΩ ≈ 9.93e-3 G0(benchmark 指南), 仅作对照, 不作闸门。
    'BPY': "Au-(4,4'-bipyridine)-Au",
    # 2026-11-15 1,4-双(甲硫基)苯(para-SMe): 硫醚锚定 Au–S(CH3)–C6H4–S(CH3)–Au,
    # S 上无 H、不脱质子, 是配位型接触(硫醚 Au–S 可到 2.6–2.7 Å, 不是硫醇盐的
    # 2.4 Å 口径)。T(E_F)/G 绿带(0.03–0.40 G0)与 Seebeck 正号都来自 Au–BDT–Au
    # 硫醇盐标定; 硫醚接触的耦合强度与输运通道不同, 对它作闸门会把一次物理上
    # 正常的算例判成"否证 H0"。显式登记族名, 让这三条记"不适用"。
    'SME': 'Au-(1,4-bis(methylthio)benzene)-Au',
    # 2026-11-17 2,6-双(乙酰硫基)芳烃(thioacetate, SAc): S 上无 H、不脱质子, 保留
    # –C(=O)CH3 的配位型接触(与 SME 同类, 只是羰基取代甲基)。T(E_F)/G 绿带
    # (0.03–0.40 G0)与 Seebeck 正号都来自 Au–BDT–Au 硫醇盐标定; 对硫酯接触作闸门
    # 会把一次物理上正常的算例判成"否证 H0"。显式登记族名, 让这三条记"不适用"。
    # 注意: 实验上 SAc 在 Au 上通常原位脱保护成硫醇盐; 本族模拟的是**保留乙酰基**
    # 的对照臂, 脱保护形态等价于已跑的 SH 批(nap-sh / az-sh / ind-sh)。
    'SAC': 'Au-(2,6-bis(acetylthio)arene)-Au',
    # 2026-11-15 烷烃二硫醇链长序列(HDT C6 / ODT C8 / DDT C10): 末端硫醇去质子成
    # 硫醇盐–Au, 输运走饱和 σ 链的隧穿通道, G 随碳数指数衰减(Xu & Tao 2003,
    # Science 301 1221, β≈1.0/碳)。T(E_F)/G 绿带(0.03–0.40 G0)与 Seebeck 正号都是
    # Au–BDT–Au 硫醇盐标定域, 对烷链作闸门会把一次物理上正常的算例判成"否证 H0"。
    # 与既有 C4 同类, 统一到同一族名('C4' 历史键保留其名, 语义等价)。
    'HDT': 'Au-alkane-dithiol-Au',
    'ODT': 'Au-alkane-dithiol-Au',
    'DDT': 'Au-alkane-dithiol-Au',
    'C6': 'Au-alkane-dithiol-Au',
    'C8': 'Au-alkane-dithiol-Au',
    'C10': 'Au-alkane-dithiol-Au',
    # 2026-11-16 1,4-苯二胺(PPD / BDA, 本仓库 run 'ppd'): 锚定原子是 –NH2 的 N, 结为
    # Au–NH2–C6H4–NH2–Au —— 配位型接触(N 孤对 -> Au), 两个 N–H 全部保留, 不是硫醇盐。
    # T(E_F)/G 绿带(0.03–0.40 G0)与 Seebeck 正号都是 Au–BDT–Au 硫醇盐标定域; 对胺锚结
    # 作闸门会把一次物理上正常的算例判成"否证 H0"(BDA 实验 G≈6.4e-3 G0 本就落在绿带外,
    # Venkataraman 2006)。显式登记族名, 让这两条记"不适用"。
    # 两个键: 'BDA' 是文献缩写(1,4-benzenediamine), 'PPD' 是 p-phenylenediamine 常用缩写。
    'BDA': 'Au-(1,4-diaminobenzene)-Au',
    'PPD': 'Au-(1,4-diaminobenzene)-Au',
}


# 2026-11-15: 共振归因族表 —— "E_F 近旁有峰"不再是错误信号, 而是**需要解释**的物理信号。
# 只有这里登记了预期通道的家族才做"文献先验"归因; 未登记族(如 SME / 2CN, 尚无一手文献
# 明确其近 E_F 通道归属)按实测 Seebeck 符号做自洽归因, detail 里标明这是自洽性检查而非
# 文献先验 —— 不把"没查到源"包装成"有源"。通道依据见 docs/criteria-source-research.md §3。
EXPECTED_RESONANCE = {
    'Au-BDT-Au': {
        'channel': 'HOMO',
        'source': {'doi': '10.1126/science.1137149',
                   'locator': '摘要: E_F 在 HOMO 上方 1.2 eV, S=+8.7+-2.1 uV/K, p 型'},
        'note': 'BDT 的 HOMO 在 E_F 下方(Reddy 2007 摘要); Thygesen 2005 §V.2 的窄峰 '
                '-1.5/-1.0 eV 为峰位佐证(PBE 级)',
    },
    "Au-(4,4'-bipyridine)-Au": {
        'channel': 'LUMO',
        'source': dict(WID, locator='Table 1(mol.4: 4,4-bipyridine, S=-9.5 uV/K)+正文'),
        'note': '吡啶 N-Au 结走 LUMO(LUMO 在 E_F 上方约 1.47-1.53 eV); 实验 S<0 '
                '(Widawsky 2012: pyridine-Au 负、amine-Au 正)',
    },
    'Au-(2,6-azulenedithiol)-Au': {
        'channel': 'HOMO',
        'source': {'doi': '10.1021/nl5010702',
                   'locator': '正文 + Fig.4(GW): E_F<0 for thiochroman linkers; 连接位序 '
                              '1,3 > 2,6 ~ 4,7 > 5,7'},
        'note': '薁为非交替烃, 谱不对称; GW 模型取 E_F=-1.5 eV(绝对共振位未给, 故只登记'
                '通道侧、不登记窗口); 本管线 S=+54.1 与 HOMO 侧一致',
    },
    'Au-alkane-dithiol-Au': {
        'channel': None,
        'source': {'doi': '10.1126/science.1087481',
                   'locator': '摘要: beta_N=1.0+-0.1/碳; 宽 gap 隧穿, 无近 E_F 共振'},
        'note': '饱和烷链 HOMO/LUMO 均远离 E_F; 出现近 E_F 峰即 warn(需解释)',
    },
    # 2026-11-16 1,4-苯二胺(胺锚 Au–NH2): 苯二胺系列的占据轨道离 Au E_F 最近, 输运是
    # hole 隧穿(Venkataraman 2007 摘要), 即 HOMO 通道; 实验 Seebeck 取正值(Widawsky 2012
    # 同时给出 pyridine-Au 负、amine-Au 正), 与 HOMO 侧自洽。
    'Au-(1,4-diaminobenzene)-Au': {
        'channel': 'HOMO',
        'source': {'doi': '10.1021/nl062923j',
                   'locator': '摘要: 苯二胺系列 "the occupied states are closest to the gold '
                              'Fermi energy" + "hole tunneling"'},
        'note': '胺锚 Au–NH2 结走 HOMO(hole 隧穿先验); 实验 S>0(Widawsky 2012: amine-Au 正、'
                'pyridine-Au 负), 符号与本族 HOMO 侧自洽',
    },
}


def system_family(system) -> str | None:
    """体系标识 -> 判据标定族名; 未登记/缺省 -> None(调用方按"全部适用"处理)。"""
    if not system:
        return None
    return SYSTEM_FAMILIES.get(str(system).strip().upper())


def is_open_shell(multiplicity, broken_symmetry: bool = False) -> bool:
    """多重度 > 1 或 BS 单重态（M=1）即开壳层（缺失/非法按闭壳层处理，与旧行为一致）。

    ``broken_symmetry`` 是 ``molecule.broken_symmetry``：FHI-aims 里 M=1 但写
    ``spin collinear``、有两套自旋通道的破缺对称单重态。判据族只对闭壳层标定过，
    它必须与 M>1 一样被降为"只记录、不作闸门"，否则单重态标签会让按族标定的
    G 包络重新变成闸门。
    """
    if broken_symmetry:
        return True
    try:
        return int(multiplicity) > 1
    except (TypeError, ValueError):
        return False


def applies(criterion, family, *, open_shell: bool = False) -> bool:
    """该判据是否对当前体系作闸门。

    未声明 applies_to 的判据普适。**按族标定的判据只在"族被登记且匹配"时作闸门**：

    - 开壳层（multiplicity>1）：判据族从未针对自旋分裂的 α/β 双通道标定过，
      借来的 G 带与 S 符号约定不能当闸门；
    - 族未知（None）：没有该族的标定依据，把别的族的数字当闸门就是过度断言；
    - 族已知但不匹配：同样只记录（2026-10-24 窄口径）。

    2026-11-20：旧实现在 family=None 时 fail-open（"宁可多判一条"），于是
    ``runs/ttf-release``（family=null、多重度 2）被 BDT 的 ``G∈[0.03,0.40]``
    与 ``S>0`` 判成 ``passed / 支持 H0``——两条数字碰巧落在 BDT 包络里，
    不是该自由基结的证据。
    """
    spec = (criterion or {}).get('applies_to') if isinstance(criterion, dict) else None
    if not spec:
        return True
    if open_shell:
        return False
    if family is None:
        return False
    return family in (spec.get('families') or ())


def lint_registry(criteria=None) -> list:
    """返回问题清单: physical 判据缺 source / 或 implemented=False 即记为问题。

    engineering 判据免源(其"依据"是程序语义, 以 note 记录)。
    """
    problems = []
    for c in (criteria if criteria is not None else CRITERIA):
        k = c.get('kind')
        if k not in ('physical', 'engineering'):
            problems.append({'name': c.get('name'), 'issue': 'kind 非法: %r' % k})
            continue
        if k == 'physical':
            src = c.get('source') or {}
            if not src.get('doi') or not src.get('locator'):
                problems.append({'name': c.get('name'), 'issue': 'physical 判据缺 source{doi,locator}'})
        ap = c.get('applies_to')
        if ap is not None:      # A(2026-10-24): 声明适用域可以, 但必须写清族名单与标定依据
            if not isinstance(ap, dict) or not ap.get('families'):
                problems.append({'name': c.get('name'),
                                 'issue': 'applies_to 缺 families(适用体系族名单)'})
            elif not ap.get('basis'):
                problems.append({'name': c.get('name'),
                                 'issue': 'applies_to 缺 basis(标定依据: 为何只对该族适用)'})
        if not c.get('implemented', False):
            problems.append({'name': c.get('name'), 'issue': 'implemented=False(仅有文档, 无闸门)'})
        # 2026-12-09 (m02283 复核 ②): 每条判据必须声明运行时归属, 否则读者会
        # 以为它被评估过。取值为 EMITTERS 之一; manual 的条目在报告里单列。
        emitter = c.get('emitter')
        if emitter not in EMITTERS:
            problems.append({'name': c.get('name'),
                             'issue': 'emitter 非法: %r(应为 %s 之一)' % (emitter, '|'.join(EMITTERS))})
    return problems


def emitter_of(name: str) -> str:
    """返回判据的发射器类别; 未注册返回空串。"""
    for c in CRITERIA:
        if c.get('name') == name:
            return c.get('emitter', '')
    return ''


def manual_criteria() -> tuple:
    """无自动发射器、需人工评估的判据名（报告里单列"未自动判定"）。"""
    return tuple(c['name'] for c in CRITERIA if c.get('emitter') == 'manual')


# P1-1: physics_verdict 与任务卡 §9 措辞的映射(v0.4 §2.2 P1-1 表)
VERDICT_WORDING = {'passed': '支持 H0', 'failed': '否证 H0', 'inconclusive': '无法判定'}
ALLOWED_ACTION = {'passed': '可进入发布(A5)/预测卡(A4)',
                  'failed': '停; 不得进入预测模式(任务卡 §7.3②)',
                  'inconclusive': '停; 须补数据或降级声明'}

# ---------------------------------------------------------------------------
# 判据余量 (C4, 2026-12-09): 判据值离"翻面"还有多远。
#
# 判定只回答"过/不过", 不回答"差多少"。报告读者因此无法区分"0.381 贴着上界
# 0.40"与"0.05 稳在带中央"。这里给每条判据算一个余量:
#
#   margin    -- 到最近通过边界的距离, **原单位**; 正值 = 仍在通过侧, 负值 = 已越界
#   relative  -- margin / |value|: 值再变化这个比例就会翻面(无量纲, 可跨判据比较)
#   side      -- 最近的边界在下界('lower')还是上界('upper')
#
# 口径由 CRITERIA 条目的可选 ``margin`` 声明给出, 而不是从 ``band`` 猜:
# 线上注册表里 ``band`` 的编码并不统一 —— ``grid_independence`` 的 band
# ``[0.01, None]`` 里 0.01 是"不得超过"的阈值(不是可接受区间下界),
# ``ph_relax_converged`` 的 ``[None, 0.01]`` 才是"可接受区间"。所以声明直接
# 写明通过侧: ``inside``(带内通过) / ``below``(不超过上界) / ``above``(不低于下界)。
#
# 返回值里的 ``status`` 是本项**显式**的缺省理由, 不允许留空:
#   computed   -- 有口径、有数值, 已算出
#   no_value   -- 有 margin 口径, 但该 emitter 没给出数值(如 phonon/checks.py)
#   no_margin  -- 有 band, 但没声明 margin 口径(尚未归类, 待补)
#   no_band    -- 判据本身是布尔/存在性判据, 没有"距离"可言(如 te_present)
# ---------------------------------------------------------------------------
MARGIN_STATUSES = ('computed', 'no_value', 'no_margin', 'no_band')


def criterion_margin(name, value) -> dict:
    """算一条判据的余量; 任何算不出的情况都给出显式 ``status``。"""
    spec = _spec(name)
    if spec is None:
        return {'status': 'no_band', 'reason': '判据未登记'}
    decl = spec.get('margin')
    if not isinstance(decl, dict) or not decl.get('mode'):
        if spec.get('band'):
            return {'status': 'no_margin', 'reason': '有 band 但未声明 margin 口径'}
        return {'status': 'no_band', 'reason': '该判据没有距离口径'}
    mode = decl.get('mode')
    unit = decl.get('unit')
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return {'status': 'no_value', 'mode': mode, 'unit': unit,
                'reason': '该 emitter 未给出数值'}
    v = float(value)
    if mode == 'inside':
        lo, hi = decl.get('bounds') or (None, None)
        cands = []
        if lo is not None:
            cands.append(('lower', v - float(lo)))
        if hi is not None:
            cands.append(('upper', float(hi) - v))
        if not cands:
            return {'status': 'no_margin', 'mode': mode, 'unit': unit,
                    'reason': 'inside 口径缺 bounds'}
        side, margin = min(cands, key=lambda item: abs(item[1]))
    elif mode == 'below':
        bound = decl.get('bound')
        if bound is None:
            return {'status': 'no_margin', 'mode': mode, 'unit': unit,
                    'reason': 'below 口径缺 bound'}
        side, margin = 'upper', float(bound) - v
    elif mode == 'above':
        bound = decl.get('bound')
        if bound is None:
            return {'status': 'no_margin', 'mode': mode, 'unit': unit,
                    'reason': 'above 口径缺 bound'}
        side, margin = 'lower', v - float(bound)
    else:
        return {'status': 'no_margin', 'mode': mode, 'unit': unit,
                'reason': '未知 margin.mode: %r' % mode}
    relative = (margin / abs(v)) if v else None
    return {'status': 'computed', 'mode': mode, 'unit': unit, 'value': v,
            'side': side, 'margin': margin, 'relative': relative}


def annotate_margins(checks) -> list:
    """给每条 check 追加 ``margin`` 字段(返回新 dict, 不改入参)。

    只改 ``criteria._check`` 是不够的: ``validate.py`` 的 ``_ok/_warn``、
    ``phonon/checks.py`` 的 ``_check`` 是各自独立的构造器, 不走这里。所以余量
    在**归约处**统一补, 覆盖所有 emitter。
    """
    out = []
    for check in checks or []:
        item = dict(check)
        item['margin'] = criterion_margin(item.get('name'), item.get('value'))
        out.append(item)
    return out


def nearest_flip(annotated_checks) -> dict | None:
    """余量最小的那条判据 —— "最脆弱闸门"及翻面所需的相对变化。

    按 ``|relative|`` 排序而不是按原单位 ``margin``: 不同判据的单位互不可比
    (Å / eV / G/G0 / %), 相对变化才是同一把尺子。
    """
    best = None
    for check in annotated_checks or []:
        if check.get('applicable') is False or check.get('physics') is False:
            continue
        margin = check.get('margin') or {}
        if margin.get('status') != 'computed':
            continue
        relative = margin.get('relative')
        if not isinstance(relative, (int, float)):
            continue
        key = abs(float(relative))
        if best is None or key < best[0]:
            best = (key, check, margin)
    if best is None:
        return None
    _, check, margin = best
    return {'name': check.get('name'),
            'passed': bool(check.get('passed')),
            'margin': margin.get('margin'),
            'relative': margin.get('relative'),
            'unit': margin.get('unit'),
            'side': margin.get('side'),
            'detail': check.get('detail')}


def margin_summary(annotated_checks) -> dict:
    """各 ``status`` 的计数, 用于验收与报告脚注(不允许留空)。"""
    counts = {status: 0 for status in MARGIN_STATUSES}
    for check in annotated_checks or []:
        status = (check.get('margin') or {}).get('status', 'no_band')
        counts[status] = counts.get(status, 0) + 1
    return counts


def physics_verdict(checks, *, open_shell: bool = False) -> dict:
    """由 checks 归约出 physics_verdict —— 工程失败与物理不通过严格分离。

    checks 为 [{'name','severity','passed',...}](validate_* 的约定)。
    任一 error 级判据未过 -> 'failed'; 否则若有 warn 级未过 -> 'inconclusive'; 否则 'passed'。
    applicable=False 的 check(判据不适用于该体系族, 见 SYSTEM_FAMILIES)只进
    not_applicable_criteria, **不参与** failed/inconclusive 归约。

    open_shell: 该 run 是否开壳层(M>1 或 BS 单重态)。为 True 且归约结果是
    ``no_applicable_gate`` 时, 措辞补一句"开壳层判据未校准, 需先标定"——否则
    "无法判定"会被读成"数据不足", 而真实原因是判据族根本没在自旋分裂数据上标定过。
    """
    if not checks:
        # 2026-11-11 本地补丁 (smj F2): 空判据列表不是"通过", 而是"无法评估"。
        return {'physics_verdict': 'inconclusive',
                'wording': VERDICT_WORDING['inconclusive'],
                'allowed_action': ALLOWED_ACTION['inconclusive'],
                'failed_criteria': [], 'inconclusive_criteria': ['no_checks'],
                'missing_evidence_criteria': [],
                'not_applicable_criteria': [], 'unregistered_checks': [],
                'nearest_flip': None,
                'margin_summary': {status: 0 for status in MARGIN_STATUSES}}
    # C4 (2026-12-09): 先把余量补到每条 check 上, 再照旧归约。余量不参与判定,
    # 只回答"这条判据离翻面还有多远"。
    checks = annotate_margins(checks)
    fam = {c['name']: c for c in CRITERIA}
    # 2026-11-20 复核 P1-2, 本地补丁 F-RECHECK-window
    evaluated_gates = [c.get('name') for c in checks or []
                       if c.get('applicable') is not False
                       and c.get('name') in _DISCRIMINATING_GATES]
    errs, warns, unknown, not_app, missing = [], [], [], [], []
    for c in checks or []:
        if c.get('applicable') is False:    # 判据对此体系不作闸门(A, 2026-10-24)
            not_app.append(c.get('name'))
            continue
        if c.get('physics') is False:
            # 纯工程检查(如 open_shell_protocol): 只进工程判定/报告, 不进科学归约。
            continue
        if c.get('passed'):
            continue
        spec = fam.get(c.get('name'))
        if spec is None:
            unknown.append(c.get('name'))
            continue
        gate = spec.get('gate', 'warn')
        if gate == 'error':
            # 2026-11-11 本地补丁 (smj F2): "证据缺失"与"证据否定假设"必须分开归约。
            # 缺 TE.dat 时没有观测可反驳 H0, 说"否证 H0"是错的; 只能"无法判定"。
            if c.get('missing'):
                missing.append(c.get('name'))
            else:
                errs.append(c.get('name'))
        elif gate == 'warn':
            warns.append(c.get('name'))
    if errs:
        v = 'failed'
    elif warns or unknown or missing:
        # 未登记判据未过时**不得**判 passed(否则新增闸门一旦忘登记就会被静默放过)
        v = 'inconclusive'
    elif not evaluated_gates:
        # 2026-11-20 复核 P1-2: 所有带 applies_to 的族闸门都 applicable=False。
        # 这不是"证据支持 H0", 而是"没有闸门可判" —— 必须 inconclusive。
        v = 'inconclusive'
        warns = ['no_applicable_gate']
    else:
        v = 'passed'
    wording = VERDICT_WORDING[v]
    if open_shell and v == 'inconclusive' and warns == ['no_applicable_gate']:
        # 2026-11-21 批 D / S5: 开壳层的"无法判定"不是数据不足, 是判据族未校准。
        wording += ('（开壳层判据未校准；如需物理解读，需先用开壳层参考体系标定 '
                    'g_in_theory_band / seebeck_sign）')
    return {'physics_verdict': v, 'wording': wording,
            'allowed_action': ALLOWED_ACTION[v],
            'failed_criteria': errs, 'inconclusive_criteria': warns,
            'missing_evidence_criteria': missing,
            'not_applicable_criteria': not_app,
            'unregistered_checks': unknown,
            'nearest_flip': nearest_flip(checks),
            'margin_summary': margin_summary(checks)}


# ---------------------------------------------------------------------------
# P1-2 评估接线 (AGD-2026-09-25-SMJ): 把已注册判据**从 run 产物实算**出来。
# 此前只注册未评估 —— T(E_F)=0.8491 / G=0.8607 这类结果需被**自动判否**,
# 而非靠人看报告(本会话 H0 裁决就是人看出来的)。
# ---------------------------------------------------------------------------
PEAK_PROMINENCE = 0.1   # 工程约定(**非物理判据**): 局部极大点的突出度门限。
#   理由: 4001 点扫描中的数值抖动会制造无数"峰"; 不设突出度则"最近峰"恒为 ~0 eV。
PEAK_SEARCH_WINDOW_EV = 1.0   # 归因窗(与 t_ef_resonance_attribution 的 band 上端一致; Thygesen 2005 §V.2)


def _check(name, value, ok, detail, applicable: bool = True, missing: bool = False):
    out = {'name': name, 'value': value, 'passed': bool(ok),
           'severity': 'error' if name in _ERROR_GATED else 'warn', 'detail': detail,
           'applicable': bool(applicable)}
    if missing:     # 2026-11-11 本地补丁 (smj F2): 该 check 未过是因为产物缺失
        out['missing'] = True
    return out


_ERROR_GATED = {c['name'] for c in CRITERIA if c.get('gate') == 'error'}
PHYSICAL_NAMES = frozenset(c['name'] for c in CRITERIA if c.get('kind') == 'physical')
# 2026-11-20 复核 P1-2, 本地补丁 F-RECHECK-window: "有判别力的族闸门" = 带 applies_to 的判据。
# 全部此类闸门都 applicable=False 时, 该 run 没有任何族标定下的物理闸门被真正评估过,
# 不能判 passed(那只是"没有闸门可判", 不是"证据支持 H0")。
_DISCRIMINATING_GATES = frozenset(c['name'] for c in CRITERIA if c.get('applies_to'))


def _spec(name):
    for c in CRITERIA:
        if c['name'] == name:
            return c
    return None


def _bf(name):
    for c in CRITERIA:
        if c['name'] == name:
            return c.get('band')
    return None


def _applicability_tail(spec, app_: bool, family, *,
                        open_shell: bool = False) -> str:
    """带 applies_to 的判据 -> detail 尾注; 未声明适用域则返回空串。

    单一出口: 所有带适用域的判据共用同一文案, 避免某条判据漏写"不适用"而让读者
    误以为它仍是闸门(2026-10-24 第二刀)。2026-11-20 起把"为什么不作闸门"写清楚:
    开壳层未校准 / 体系族未知 / 该族不在名单里，三者含义不同。
    """
    if not (spec or {}).get('applies_to'):
        return ''
    if app_:
        reason = '适用'
    elif open_shell:
        reason = '不适用(开壳层未校准, 仅记录)'
    elif family is None:
        reason = '不适用(体系族未知, 无标定依据, 仅记录)'
    else:
        reason = '不适用(该族未标定, 仅记录)'
    return '[适用域: %s; 体系族 %s]' % (reason, family or '未知')


def significant_peaks(rows, prominence=PEAK_PROMINENCE, half_window=200):
    """T(E) 的显著局部极大点 -> [(E-EF_eV, T)]。

    prominence 为工程约定(见上); half_window 是求"两侧谷底"的采样半径(点数)。
    """
    out = []
    n = len(rows)
    for i in range(1, n - 1):
        ti = rows[i][2]
        if ti < rows[i - 1][2] or ti < rows[i + 1][2]:
            continue
        lo_l = min(r[2] for r in rows[max(0, i - half_window):i + 1])
        lo_r = min(r[2] for r in rows[i:min(n, i + half_window + 1)])
        if ti - max(lo_l, lo_r) >= prominence:
            out.append((rows[i][1], ti))
    return out


def evaluate_run_criteria(run_dir, temperature: float = 300.0, system=None,
                          multiplicity=None, broken_symmetry: bool = False) -> list:
    """从 run 产物实算物理判据; 无产物则返回一条 error 级 ``te_present``。

    2026-11-11 本地补丁 (smj F2): 旧实现返回 ``[]``, 而 ``physics_verdict([])``
    会落到 ``else: 'passed'`` —— 一个只有空 ``aitranss_te/`` 目录的 run 因此被
    判"支持 H0"。缺产物只能意味着"无法评估", 不能意味着"通过"。

    system: 体系标识(TaskCard.material 等), 决定带 applies_to 的判据是否作闸门。
    未登记体系 -> 族未知 -> 按族标定的判据只记录不作闸门（2026-11-20 起；旧实现
    fail-open，把 BDT 的包络套到别的体系上）。
    multiplicity: 分子多重度; >1 即开壳层, 按族标定的判据一律不作闸门（判据族
    只针对闭壳层标定过）。
    broken_symmetry: ``molecule.broken_symmetry``（M=1 的 BS 单重态，同样开壳层）。
    """
    from .landauer import FERMI_WINDOW_KBT, analyze_te, read_te_ordered
    family = system_family(system)
    open_shell = is_open_shell(multiplicity, broken_symmetry=broken_symmetry)
    d = Path(run_dir)
    te = d / 'TE.dat'
    if not te.exists():
        return [_check('te_present', None, False,
                       '缺 TE.dat: 物理判据无法评估, 不得视为通过(2026-11-11 本地补丁 F2)',
                       missing=True)]
    try:
        res = analyze_te(te, temperature=temperature)
        # 2026-11-20 复审 P1-3: 峰检测/窗口判据必须与积分共用同一套升序行 ——
        # 旧实现这里又按文件行序读了一遍, 乱序谱的"相邻行"不是"相邻能量"。
        rows, order = read_te_ordered(te)
    except Exception as exc:                                    # 解析失败不静默
        # 2026-11-15: t_ef_magnitude 取消后, 解析失败归到 te_present(存在但不可解析),
        # 仍按"证据缺失"处理, 不得判 passed。
        return [_check('te_present', None, False,
                       'TE.dat 存在但解析失败, 物理判据无法评估: %s' % exc,
                       missing=True)]

    checks = []
    # ⓪ 能量窗必须跨 E_F(2026-11-20 复核 P1-2, 本地补丁 F-RECHECK-window):
    # 整窗落在 E_F 一侧时, 费米窗权重全在同一侧, L0/L1/L2 不是 E_F 处的展开,
    # S 的符号与量级都没有意义 —— 这种谱必须判 failed, 而不是靠"族闸门不适用"放过。
    energies = [r[1] for r in rows]
    lo_ev, hi_ev = min(energies), max(energies)
    covers = lo_ev <= 0.0 <= hi_ev
    checks.append(_check(
        'te_window_covers_efermi', [round(lo_ev, 6), round(hi_ev, 6)], covers,
        '能量窗 E-E_F ∈ [%+.4f, %+.4f] eV %s 0: %s'
        % (lo_ev, hi_ev, '跨越' if covers else '**未跨越**',
           '正常' if covers else '整窗在 E_F 一侧, Seebeck/ZT 无物理意义')
        + ('' if order == 'ascending'
           else ' [输入行序 %s, 已按 E 升序校验]' % order)))

    # ⓪b 费米窗覆盖(2026-11-20 复审 P1-1, 本地补丁 F-RECHECK-coverage):
    # 跨 0 只是必要条件。窗口窄到端点占据差远小于 1 时, ∫T·(-∂f/∂E)dE 放弃了大
    # 部分费米窗权重: G 被系统性低估, S 的符号由端点截断决定。这是**证据不足**
    # (missing) 而不是物理否证, 故归约 inconclusive 而非 failed。
    window = res.get('thermal_window') or {}
    coverage = float(window.get('coverage', 0.0))
    covered = coverage >= MIN_THERMAL_COVERAGE
    checks.append(_check(
        'te_thermal_window_coverage', round(coverage, 6), covered,
        '温度 %.0f K, kBT=%.2f meV: 能量窗 [%+.4f, %+.4f] eV = [%+.2f, %+.2f] kBT; '
        '费米窗覆盖 f(E_min)-f(E_max)=%.4f (门限 %.2f)%s'
        % (temperature, 1000.0 * window.get('kbt_ev', 0.0),
           window.get('e_min_ev', lo_ev), window.get('e_max_ev', hi_ev),
           window.get('lower_kbt', 0.0), window.get('upper_kbt', 0.0),
           coverage, MIN_THERMAL_COVERAGE,
           '' if covered else '; 覆盖不足: 截窗积分低估 G, S 符号可被端点带偏'
                              ' -> 证据不足, 不判 passed'),
        missing=not covered))

    # ⓪c 费米窗求积充分性(2026-11-21 复审 R1, 本地补丁 F-RECHECK-quadrature):
    # 端点覆盖判据与网格密度无关。E_F 附近只有 1-2 个采样点时, 梯形求积低估权重
    # 积分、把一阶矩推向一侧 —— 常数谱也能报出 +169 uV/K。同属"证据不足"而非否证。
    # 一阶矩只在窗口完整(覆盖已达标)时才有意义: 截断窗的重心本来就偏, 由覆盖判据负责。
    quad = res.get('fermi_quadrature') or {}
    ratio = quad.get('ratio')
    moment = quad.get('first_moment_kbt')
    step = quad.get('min_step_in_window_ev')
    moment_relevant = covered and moment is not None
    dense = (ratio is not None and ratio >= MIN_QUADRATURE_RATIO
             and (not moment_relevant or abs(moment) <= MAX_FERMI_MOMENT_KBT))
    checks.append(_check(
        'te_fermi_quadrature', None if ratio is None else round(ratio, 4), dense,
        '温度 %.0f K, kBT=%.2f meV: E_F±%.1f kBT 内 %d 个采样点(最小步长 %s); '
        '权重积分/精确覆盖=%s (门限 %.2f), 权重一阶矩=%s kBT (门限 ±%.2f)%s%s'
        % (temperature, 1000.0 * quad.get('kbt_ev', 0.0), FERMI_WINDOW_KBT,
           quad.get('points_in_window', 0),
           '—' if step is None else '%.2f meV' % (1000.0 * step),
           '—' if ratio is None else '%.4f' % ratio, MIN_QUADRATURE_RATIO,
           '—' if moment is None else '%+.4f' % moment, MAX_FERMI_MOMENT_KBT,
           '' if moment_relevant else ' (窗口不完整, 一阶矩仅作诊断)',
           '' if dense else '; 网格不足以分辨费米窗, 求积误差已污染 G/S'
                             ' -> 证据不足, 不判 passed'),
        missing=not dense))
    # ① E_F 近旁的显著透射峰: 按族归因(2026-11-15: "有峰"从错误信号改为需解释的物理信号)
    pk = [p for p in significant_peaks(rows) if abs(p[0]) <= PEAK_SEARCH_WINDOW_EV]
    band_lo, band_hi = _bf('t_ef_resonance_attribution') or (0.15, 1.0)
    entry = EXPECTED_RESONANCE.get(family) if family else None
    s = res.get('S_uV_per_K')
    if entry:
        channel = entry.get('channel')
        why = '族表(%s): %s' % (family, entry.get('note', ''))
    elif s is None:
        channel, why = None, '未登记族且无 Seebeck 可依'
    elif s == 0:
        channel, why = None, '未登记族且 S=0, 通道无法归因'
    else:
        channel = 'HOMO' if s > 0 else 'LUMO'
        why = ('未登记族: 按实测 S=%+.1f uV/K 符号自洽归因'
               '(自洽性检查, 非文献先验)' % s)
    if not pk:
        checks.append(_check('t_ef_resonance_attribution', None, True,
                             'E_F±%.1f eV 内无显著峰(突出度门限 %.2f 为工程约定)'
                             % (PEAK_SEARCH_WINDOW_EV, PEAK_PROMINENCE)))
    else:
        dpk = min(pk, key=lambda p: abs(p[0]))
        delta = dpk[0]
        ok_side = (channel == 'HOMO' and delta < 0) or (channel == 'LUMO' and delta > 0)
        ok_dist = band_lo <= abs(delta) <= band_hi
        if channel is None:
            checks.append(_check('t_ef_resonance_attribution', round(abs(delta), 4), False,
                                 'E_F 近旁 %+.4f eV 处有显著峰(T=%.4f), 但通道无法归因(%s); 需解释'
                                 % (delta, dpk[1], why)))
        elif ok_side and ok_dist:
            checks.append(_check('t_ef_resonance_attribution', round(abs(delta), 4), True,
                                 'E_F 近旁 %+.4f eV 处有显著峰(T=%.4f), 在预期 %s 侧且 '
                                 '|ΔE|∈[%.2f,%.1f] eV -> 已归因; %s'
                                 % (delta, dpk[1], channel, band_lo, band_hi, why)))
        else:
            reason = (('侧别不符(预期 %s 侧)' % channel) if not ok_side
                      else ('距 E_F 过近(<%.2f eV)' % band_lo))
            checks.append(_check('t_ef_resonance_attribution', round(abs(delta), 4), False,
                                 'E_F 近旁 %+.4f eV 处有显著峰(T=%.4f); %s; 需解释; %s'
                                 % (delta, dpk[1], reason, why)))

    # ② G 落在理论带(G/G0 = L0) —— 2026-11-20: 开壳层/未知族只记录不作闸门
    g = res.get('L0')
    spec = _spec('g_in_theory_band') or {}
    app_ = applies(spec, family, open_shell=open_shell)
    glo, ghi = _bf('g_in_theory_band') or (None, None)
    if g is not None:
        checks.append(_check('g_in_theory_band', g, glo <= g <= ghi,
                             'G=%.4f G0 带 %.2f-%.2f (派生包络, Thygesen 2005 §V.2)%s'
                             % (g, glo, ghi, _applicability_tail(
                                 spec, app_, family, open_shell=open_shell)),
                             applicable=app_))

    # ③ Seebeck 符号(铁律: Au-BDT-Au 为正) —— A(2026-10-24): 带适用域, 仅该族作闸门
    s = res.get('S_uV_per_K')
    if s is not None:
        spec = _spec('seebeck_sign') or {}
        app_ = applies(spec, family, open_shell=open_shell)
        detail = ('S=%+.4f uV/K 应为正(Reddy 2007 +8.7+-2.1)' % s
                  + _applicability_tail(spec, app_, family, open_shell=open_shell))
        checks.append(_check('seebeck_sign', s, s > 0, detail, applicable=app_))

    # ④ k_e / ZT_e 非负(来源待补, 故 warn)
    ke, zt = res.get('k_e_pW_per_K'), res.get('ZT_electronic')
    if ke is not None and zt is not None:
        checks.append(_check('k_e_zt_order', {'k_e': ke, 'ZT_e': zt}, ke >= 0 and zt >= 0,
                             'k_e=%.4f pW/K, ZT_e=%.6f 应非负(来源待补)' % (ke, zt)))

    # ⑤ spin 通道与总输运自洽（2026-11-21 批 B, S2; engineering/error）。
    # 开壳层的分通道量由 analyze_te_spin 写在同一 results.json 的 spin 块里。
    # 闭壳层、旧产物（只有 L0、没有分通道 L1/L2）不做闸门，避免把"未升级产物"
    # 判成工程故障；重跑 junction_analyze 后该判据自动生效。
    #
    # 2026-11-22 复审 P0-3：validate 传入的是 te.parent（即 <run>/aitranss_te），
    # 而 junction_analyze 把 results.json 写在 <run>/junction_analyze/ 下。
    # 旧实现只看 d/results.json，导致该判据在标准分目录布局里恒 applicable=False。
    spin = None
    candidates = (
        d / 'results.json',
        d.parent / 'junction_analyze' / 'results.json',
        d.parent / 'results.json',
    )
    results_path = next((path for path in candidates if path.is_file()), None)
    if results_path is not None:
        try:
            payload = json.loads(results_path.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            payload = None
        if isinstance(payload, dict) and isinstance(payload.get('spin'), dict):
            spin = payload['spin']
    numbers = ('g_over_g0_total', 'L0_alpha', 'L0_beta',
               'S_alpha_uV_per_K', 'S_beta_uV_per_K', 'S_total_uV_per_K')
    usable = (spin is not None and spin.get('channels') == 2
              and all(isinstance(spin.get(k), (int, float)) for k in numbers))
    if not open_shell:
        checks.append(_check('spin_channel_consistency', None, True,
                             '闭壳层无 α/β 通道，无需核对分通道自洽',
                             applicable=False))
    elif not usable:
        checks.append(_check(
            'spin_channel_consistency', None, True,
            'results.json 缺分通道 L1/L2（旧产物或非双通道）：无法核对 '
            'Sα/Sβ 与总 S 的自洽，重跑 junction_analyze 后可判',
            applicable=False))
    else:
        g_total = float(spin['g_over_g0_total'])
        l0_alpha = float(spin['L0_alpha'])
        l0_beta = float(spin['L0_beta'])
        s_alpha = float(spin['S_alpha_uV_per_K'])
        s_beta = float(spin['S_beta_uV_per_K'])
        s_total = float(spin['S_total_uV_per_K'])
        g_expect = 0.5 * (l0_alpha + l0_beta)
        g_ok = math.isclose(g_total, g_expect, rel_tol=1e-9, abs_tol=1e-15)
        sum_l0 = l0_alpha + l0_beta
        s_weighted = ((l0_alpha * s_alpha + l0_beta * s_beta) / sum_l0
                      if sum_l0 else None)
        s_ok = (s_weighted is not None
                and math.isclose(s_total, s_weighted, rel_tol=1e-6, abs_tol=1e-9))
        detail = ('G_total=%.6f G0，0.5*(L0α+L0β)=%.6f（相对门限 1e-9）%s；'
                  'S_total=%+.4f μV/K，加权平均=%s（相对门限 1e-6）%s'
                  % (g_total, g_expect, '' if g_ok else ' 不自洽',
                     s_total,
                     '—' if s_weighted is None else '%+.4f' % s_weighted,
                     '' if s_ok else ' 不自洽'))
        checks.append(_check('spin_channel_consistency',
                             {'G_total': g_total, 'S_total': s_total},
                             g_ok and s_ok, detail))
    return checks
