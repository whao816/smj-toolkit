# 文档索引

## 当前参考

- [项目状态与版本一览（2026-12-11）](status-2026-12-11.md) —— 0.4.3 版本状态、tag/Release 对照（含 v0.4.1 无提交、v0.4.2 半成品）、自 v0.4.0 以来的改动、方法文档重建与已知问题
- [0.4.3 验证记录](validation-0.4.3.md) —— 发布前置核对（版本/生成物/构建/测试/CI）、功能级证据与未验证边界；本版未新跑集群计算
- [0.4.3 发布说明](release-0.4.3-notes.md) —— GitHub Release 正文：接触放置默认、电极侧检查、可信度层、升级注意与已知限制
- [0.4.2 历史 Release 说明（2026-12-11 补建）](release-0.4.2-notes.md) —— tag v0.4.2 指向的 8394146 是不完整快照（plot_te_compare 缺失、PROVENANCE 不一致、CI 红），只作历史锚点、无附件
- [已验证体系（0.2.0 电子链 / 0.3.0 SIESTA）](verified-systems.md) —— README §2 的数值表与边界：AIMS 三体系与 bpy/ppd 的 k 收敛、物理 inconclusive
- [声子热导运维手册](thermal-ops.md) —— README §10.1：η×步长扫参与外推、跨 run 比较、数组补跑、环境/收敛记录、历史审计账
- [测试与离线演练](testing.md) —— FakeTransport 演练、`@@SENT/@@QRC/@@ID` 探针协议、local 模式与测试/CI 约定
- [报告、判定与溯源](report-and-provenance.md) —— README §9 细节：判定语义、连接核对闸门、run_spec 溯源、收敛扫描
- [与上游 AgenticDFT 的关系](upstream-relationship.md) —— 内核自维护、结果同源契约、PROVENANCE 台账与维护命令
- [故障排查](troubleshooting.md) —— 症状表与「state 对账 → preflight → 集群日志 → 报告/判定」排查顺序
- [可信度工程开发计划（2026-12-09）](credibility-devplan-2026-12-09.md) —— 准确/精确/灵敏三轴的术语落地：不确定度预算（Type A/B 分栏）、判据 `margin` 与保护带、蜕变关系 ratchet、基准表双列与置信度分级；五条工作线、里程碑（v0.5.0 / v0.6.0）与对近期计划的调整
- [0.4.0 验证记录](validation-0.4.0.md) —— ΔSCF 在 gpu1 的真实探针（H₂O₂，作业 26978）与 5.4.2 的 Madelung 口径（Emadel 已进总能）、bpy flat 接触矩阵真实结果与 adatom 中止记录
- [0.4.0 发布说明](release-0.4.0-notes.md) —— GitHub Release 正文：contacts/ΔSCF 亮点、Madelung 口径修正、实测验证与已知限制
- [0.3.0 发布说明](release-0.3.0-notes.md) —— GitHub Release 正文：亮点、验证范围、升级注意（与 0.3.0rc1 代码相同）、已知限制、附件
- [0.3.0 验证记录](validation-0.3.0.md) —— 发布前置核对表（版本/provenance/demo/测试/构建）、SIESTA 端到端与 k 收敛、热导层序修复与自旋链口径、未验证边界与复现命令
- [0.4.0 接触构型与 ΔSCF 设计与实现计划（2026-11-29）](contacts-dscf-devplan-2026-11-29.md) —— `smj contacts plan|compare` 与可选阶段 `molecule_dscf` 的范围、命令面、配置/阶段契约、硬验收、测试与交付顺序
- [SIESTA 零偏压电子输运路线设计](siesta-zero-bias-transport-design.md) —— 平坦或针尖 Au(111) 接触的六阶段方案、数据交接与验收条件
- [SIESTA 零偏压路线验证记录（2026-11-27）](validation-siesta-2026-11-27.md) —— gpu1 上 bpy/ppd 两套平坦 Au(111) 接触的六阶段真实运行：工程证据、G/G₀、物理 `inconclusive` 的边界与复现命令
- [SIESTA 横向 k 点与屏蔽验证记录（2026-11-28）](validation-siesta-kconv-2026-11-28.md) —— bpy 3×3→5×5 与 5×5→7×7 均未达 1%（+22.9%/+5.6%），ppd 3×3→5×5 为 −0.7%；屏蔽两例均 passed，含 E_F 偏移与判定口径
- [计算流程梳理](smj-计算流程梳理.md) —— 六阶段流程、逐步命令与默认参数、验收判据、资源模型、已知限制（0.2.x 口径；步骤 4 已参数化为「构建电极」：source / element / a_lattice；步骤 3 锚定支持任意元素，strip_thiol_h 三态；复核门含连接核对（原 A2），默认自动登记）
- [科学性要求与判定标准调研](smj-科学性要求与判定标准调研.md) —— 四层判据（实现/数值/物理/外部有效）、分阶段必要条件、量化阈值与文献证据
- [判据来源核验](criteria-source-research.md) —— `au_s_bond`、共振归因、`g_in_theory_band` 的一手来源核验与处置记录
- [计算 benchmark 表](benchmark-research-computational.md) —— 12 个文献计算行（BDT/BDA/BDCN/BP/HDA/C60/SMePh 等）+ smj 0.2.0 实测对齐口径
- [实验 benchmark 表](benchmark-research-experimental.md) —— 单分子结电导/热电势的实验值、分布与可比性说明
- [0.2.0 验证记录](validation-0.2.0.md) —— Slurm 三体系真实运行数据
- [0.2.2rc1 验证记录](validation-0.2.2rc1.md) —— 复核修复后的可验证状态：397 项测试、七项自检、demo 数值基线与产物 sha256
- [AutoSMJ 自动化流程中的 DFT 方法（v1.2）](AutoSMJ_DFT方法说明_v1.2.md) —— 主链 DFT 设置（FHI-aims 221103 / PBE / light / TS-vdW / scalar ZORA；Aitranss NEGF σ=0.05/0.10 Ha、300 K）与程序实跑过的算例（82 条主链 run；2026-12-11 按当前 runs/ 重建，附录含 57 条完整链与 2026-11-22 新臂）；§10 列出未验证边界
- [light vs tight 整链输运对照（2026-11-22）](validation-light-vs-tight-2026-11-22.md) —— AZ-dithiol/2CN 四臂整链：tight 相对 light 的 L0/S/ZT 差异；2CN 的 S/ZT 对档位高度敏感（light 档不可定量）
- [vdW 开关整链输运对照（2026-11-22）](validation-vdw-onoff-2026-11-22.md) —— 只切 TS-vdW 的两臂整链差异；差异来自弛豫几何，方向/幅度体系相关，不可外推
- [验证数据入库副本](validation-data/README.md) —— 上述两组对照六臂的精简导出（state/run_spec/几何/TE.dat/results.json + MANIFEST sha256；`runs/` 的入库快照，`aims.out` 不入库）
- [旧 run 重评记录（2026-11-16）](runs-reverdict-2026-11-16.md) —— 当前判据口径下全部既有 run 的 manifest/report 重算、新旧判定对照与 fail-safe 说明
- [外部评审报告的逐条复核（2026-11-20）](review-recheck-2026-11-20.md) —— 对 `0f7b3c4` 评审报告 7 条问题 / 3 条后续 / 验证范围声明的核实：成立与不成立、证据与复现、原报告说轻或说重之处，以及复核新增发现
- [复核问题修复计划（2026-11-20）](fix-plan-2026-11-20.md) —— 依据复核报告落地的 13 项修复（R1–R13）：分层（上游同步 / 本包 wrapper）、阶段与依赖、逐项验收标准、测试清单、兼容性与需要拍板的 5 个决策点
- [A 方案实施计划（2026-11-20）](split-plan-2026-11-20.md) —— junction 内核改由本仓维护：目录与命名去「副本」化、同步机制退役、结果契约（demo 基线 + 对账脚本）替代代码同源、R12 收口
- [自由基单分子结：实现对照与开发规划](自由基单分子结-实现对照与开发规划.md) —— 把外部调研文档翻译成 smj 口径：自旋/电荷/输运链逐条对照、口径差异、缺口清单与后续工作优先级
- [自由基支线改进计划（2026-11-21）](plan-radical-2026-11-21.md) —— 在既有自旋链上补证据与闸门：Hirshfeld 自旋分区（S1）、自旋分辨热输运（S2）、单列 TE 硬闸门（S3）、BS 局部证据（S4）、口径与一致性检查（S5）、真实 run 集成回归（S6）、文档（S7），含批次、决策点与验收

## 历史档案（archive/）

- [AutoSMJ_DFT方法说明 v1.0](archive/AutoSMJ_DFT方法说明_v1.0.md)、[v1.1](archive/AutoSMJ_DFT方法说明_v1.1.md) —— 方法说明的早期版本（v1.2 见上）
- [项目分析报告](archive/smj-项目分析报告.md)
- [修复计划](archive/smj-修复计划.md)
- [0.1.2 计划](archive/smj-0.1.2计划.md)
- [独立打包设计](archive/smj-standalone-package.md)

根目录保留：README.md（项目说明与安装）、CHANGELOG.md、LICENSE、pyproject.toml。
