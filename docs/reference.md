# smj 参考表（机器生成）

> 本文件由 `python scripts/gen_docs.py` 生成，**不要手改**。
> CI 用 `python scripts/gen_docs.py --check` 校验与代码一致。
> 流程、物理口径与踩坑见 [smj-计算流程梳理.md](smj-计算流程梳理.md)。

## 0. 版本

- 包版本：`0.4.3`

## 1. CLI 子命令

全局参数写在子命令之前（``smj --config ... <子命令>``）：

| 参数 | 说明 |
|---|---|
| `--version` | show program's version number and exit |

子命令：

| 命令 | 参数 | 说明 |
|---|---|---|
| `smj init` | `path` | 目标目录或 yaml 路径（默认当前目录） |
| `smj init` | `--name` | run 名称（默认取目录名的小写 slug） |
| `smj init` | `--xyz` | molecule.xyz 路径（默认 molecule.xyz） |
| `smj init` | `--mode` | run.mode（默认 dry-run） |
| `smj init` | `--force` | 覆盖已存在的配置 |
| `smj init` | `--debug` | 出错时打印完整 traceback |
| `smj conformers` | `-q`, `--quiet` | 不打印进度信息 |
| `smj conformers` | `--json` | 以 JSON 输出结果 |
| `smj conformers` | `--debug` | 出错时打印完整 traceback |
| `smj conformers` | `--smiles`（必填） | 分子 SMILES（写清 E/Z；只处理裸分子，不带金属） |
| `smj conformers` | `--dir` | 输出目录（默认当前目录） |
| `smj conformers` | `--out` | rank 1 的文件名（默认 molecule.xyz） |
| `smj conformers` | `--n` | ETKDGv3 候选数（默认 20） |
| `smj conformers` | `--keep` | 去重后保留数（默认 3；刚性分子自然少于 K） |
| `smj conformers` | `--seed` | ETKDGv3 种子（默认 42；0 会生成重复构象，被拒绝） |
| `smj conformers` | `--rmsd-tol` | 重原子 RMSD 去重阈值（Å，默认 0.25） |
| `smj variants` | `-q`, `--quiet` | 不打印进度信息 |
| `smj variants` | `--json` | 以 JSON 输出结果 |
| `smj variants` | `--debug` | 出错时打印完整 traceback |
| `smj variants` | `--xyz`（必填） | 中性分子几何（molecule.xyz / opt.xyz） |
| `smj variants` | `--dir` | 输出目录（默认 variants/） |
| `smj variants` | `--kind` | 生成哪条臂（默认 both） |
| `smj variants` | `--charge` | 输入分子的总电荷（默认 0） |
| `smj variants` | `--multiplicity` | 输入分子的多重度（默认 1；电子数不变，两条臂沿用） |
| `smj variants` | `--anchor` | 锚定元素（默认 S；Se 等用逗号分隔） |
| `smj variants` | `--au-distance` | 金帽沿原 S–H 方向的距离（Å，默认 2.40） |
| `smj species` | `-q`, `--quiet` | 不打印进度信息 |
| `smj species` | `--json` | 以 JSON 输出结果 |
| `smj species` | `--debug` | 出错时打印完整 traceback |
| `smj species` | `--dir`（必填） | species 目录（cluster.species_dir 或 paths.species_defaults） |
| `smj species` | `--xyz` | 只审计这个分子用到的元素（省掉 --elements） |
| `smj species` | `--elements` | 逗号分隔的元素（如 S,C,H,Au） |
| `smj species` | `--label` | 配置里的标签（如 light）；与文件头不符时给警告 |
| `smj species` | `--out` | 把审计结果写成 JSON（建议 species.json） |
| `smj ensemble` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj ensemble` | `-q`, `--quiet` | 不打印进度信息 |
| `smj ensemble` | `--json` | 以 JSON 输出结果 |
| `smj ensemble` | `--debug` | 出错时打印完整 traceback |
| `smj ensemble` | `--dir` | 工作目录（默认 ensemble/） |
| `smj ensemble` | `--smiles` | 分子 SMILES（生成模式必填） |
| `smj ensemble` | `--n` | ETKDGv3 候选数（默认 20） |
| `smj ensemble` | `--keep` | 去重后保留数（默认 3） |
| `smj ensemble` | `--seed` | ETKDGv3 种子（默认 42；0 会生成重复构象，被拒绝） |
| `smj ensemble` | `--rmsd-tol` | 重原子 RMSD 去重阈值（Å，默认 0.25） |
| `smj ensemble` | `--run-root` | 各构象 run 目录的父目录（默认 run/） |
| `smj ensemble` | `--report` | 只汇总已有 run 的 results.json（不生成） |
| `smj plan` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj plan` | `-q`, `--quiet` | 不打印进度信息 |
| `smj plan` | `--json` | 以 JSON 输出结果 |
| `smj plan` | `--debug` | 出错时打印完整 traceback |
| `smj preflight` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj preflight` | `-q`, `--quiet` | 不打印进度信息 |
| `smj preflight` | `--json` | 以 JSON 输出结果 |
| `smj preflight` | `--debug` | 出错时打印完整 traceback |
| `smj preflight` | `--stage` | 只检查某个阶段 |
| `smj preflight` | `--no-remote` | 跳过远端检查（离线时使用） |
| `smj stage` | `stage`（必填） | 阶段名或别名: molecule_opt, aims_tip_relax, electrode_build, aims_scf, aitranss_te, junction_analyze |
| `smj stage` | `--prepare` | 只生成阶段输入 |
| `smj stage` | `--submit` | 提交已 prepare 的阶段 |
| `smj stage` | `--wait` | 等待已提交作业结束 |
| `smj stage` | `--collect` | 回取产物并解析 |
| `smj stage` | `--run` | prepare→submit→wait→collect（默认） |
| `smj stage` | `--xyz` | 分子结构 xyz（覆盖 molecule.xyz） |
| `smj stage` | `--geometry` | 电极结几何文件（覆盖 electrode_build 输入） |
| `smj stage` | `--scf-dir` | aims_scf 输出目录覆盖 |
| `smj stage` | `--te` | TE.dat / tcontrol 输入目录覆盖 |
| `smj stage` | `--metadata` | 电极元数据 JSON 覆盖 |
| `smj stage` | `--out` | 结果输出目录覆盖 |
| `smj stage` | `--run-dir` | 覆盖 run 目录（构象/对照臂并行跑时各臂互不覆盖产物） |
| `smj stage` | `--dry-run` | 只生成输入，不提交 |
| `smj stage` | `--force` | 允许重跑/覆盖已完成阶段 |
| `smj stage` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj stage` | `-q`, `--quiet` | 不打印进度信息 |
| `smj stage` | `--json` | 以 JSON 输出结果 |
| `smj stage` | `--debug` | 出错时打印完整 traceback |
| `smj thermal` | `--stage` | 只操作一个阶段: thermal_device, thermal_relax, thermal_fc, thermal_analyze |
| `smj thermal` | `--prepare` | 只生成输入，不提交 |
| `smj thermal` | `--submit` | 只提交 |
| `smj thermal` | `--wait` | 只等待 |
| `smj thermal` | `--collect` | 只解析产物 |
| `smj thermal` | `--run` | prepare→submit→wait→collect |
| `smj thermal` | `--analyze-only` | 只重算 NEGF/Landauer（力常数已在盘上，不碰集群） |
| `smj thermal` | `--retry` | 只重跑 thermal_fc 数组作业里失败/未收敛的槽位。SPEC 是逗号分隔的下标（如 17,203），或 missing / not-converged / unknown（从 fc_summary.json 读）。重跑后收尾步骤会自动重拼 forces_all.json |
| `smj thermal` | `--sensitivity` | 用已有 force_constants.npy 扫 η 与能量步长（不碰集群），写 sensitivity.json 并给出 η→0 外推 |
| `smj thermal` | `--dry-run` | 只生成输入 |
| `smj thermal` | `--force` | 允许重跑/覆盖 |
| `smj thermal` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj thermal` | `-q`, `--quiet` | 不打印进度信息 |
| `smj thermal` | `--json` | 以 JSON 输出结果 |
| `smj thermal` | `--debug` | 出错时打印完整 traceback |
| `smj run` | `stage` | 只跑单个阶段（等价于 --from/--to 同一阶段） |
| `smj run` | `--from` | 起始阶段（含） |
| `smj run` | `--to` | 结束阶段（含） |
| `smj run` | `--keep-going` | 阶段失败后继续后续阶段 |
| `smj run` | `--fail-fast` | 阶段失败立即停止（默认） |
| `smj run` | `--dry-run` | 只生成输入，不提交 |
| `smj run` | `--force` | 重跑已完成阶段 |
| `smj run` | `--xyz` | 分子结构 xyz（覆盖 molecule.xyz） |
| `smj run` | `--geometry` | 电极结几何文件（覆盖 electrode_build 输入） |
| `smj run` | `--scf-dir` | aims_scf 输出目录覆盖 |
| `smj run` | `--te` | TE.dat / tcontrol 输入目录覆盖 |
| `smj run` | `--metadata` | 电极元数据 JSON 覆盖 |
| `smj run` | `--out` | 结果输出目录覆盖 |
| `smj run` | `--run-dir` | 覆盖 run 目录（构象/对照臂并行跑时各臂互不覆盖产物） |
| `smj run` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj run` | `-q`, `--quiet` | 不打印进度信息 |
| `smj run` | `--json` | 以 JSON 输出结果 |
| `smj run` | `--debug` | 出错时打印完整 traceback |
| `smj status` | `stage` | 只看某个阶段 |
| `smj status` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj status` | `-q`, `--quiet` | 不打印进度信息 |
| `smj status` | `--json` | 以 JSON 输出结果 |
| `smj status` | `--debug` | 出错时打印完整 traceback |
| `smj report` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj report` | `-q`, `--quiet` | 不打印进度信息 |
| `smj report` | `--json` | 以 JSON 输出结果 |
| `smj report` | `--debug` | 出错时打印完整 traceback |
| `smj report` | `--force` | 覆盖已存在的报告 |
| `smj report` | `--no-checks` | 不计算物理判据（默认会算并写入 manifest.verdict） |
| `smj report` | `--strict` | 判定失败/被阻断时退出码为 1（默认只要报告写成功就是 0） |
| `smj analyze` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj analyze` | `-q`, `--quiet` | 不打印进度信息 |
| `smj analyze` | `--json` | 以 JSON 输出结果 |
| `smj analyze` | `--debug` | 出错时打印完整 traceback |
| `smj analyze` | `--force` | 覆盖已有分析结果 |
| `smj analyze` | `--plot` | 同时出 T(E) 图（缺省写到 TE.dat 同目录 T_E_plot.png） |
| `smj analyze` | `--fermi-sensitivity` | 只做 E_F 灵敏度诊断（不跑阶段）：±shift-ev 重算 G，并把目标 G/G0 反解成所需费米能平移量 |
| `smj analyze` | `--shift-ev` | 灵敏度差分的费米能平移量（默认 0.01 eV） |
| `smj analyze` | `--target` | 反解目标电导 G/G0（可重复）；给出时报告所需 ΔE_F 与归因 |
| `smj analyze` | `--te` | 直接指定 TE.dat（默认取 run 的 aitranss_te/TE.dat） |
| `smj budget` | `run` | run 目录（含 aitranss_te/TE.dat；默认当前目录） |
| `smj budget` | `--variant` | 同源变体目录（如 light/tight），只进 B 类单边带 |
| `smj budget` | `--kconv` | siesta-kconv 的 kconv.json；缺省该轴写 not_assessed |
| `smj budget` | `--temperature` | 温度（默认 300 K） |
| `smj budget` | `--alignment-ev` | E_F 对齐误差的输入（默认 0.01 eV） |
| `smj budget` | `-o`, `--output` | 预算 JSON 路径（默认 <run>/junction_analyze/uncertainty.json） |
| `smj budget` | `-q`, `--quiet` | 不打印进度信息 |
| `smj budget` | `--json` | 以 JSON 输出结果 |
| `smj budget` | `--debug` | 出错时打印完整 traceback |
| `smj benchmark` | `run` | 算例目录（可选；给了才算本计算/文献） |
| `smj benchmark` | `--family` | 锚点家族：2cn, az, bda, bdt, bpy, c60, hda, odt, smeph |
| `smj benchmark` | `--temperature` | 温度 (K)，默认 300 |
| `smj benchmark` | `-q`, `--quiet` | 不打印进度信息 |
| `smj benchmark` | `--json` | 以 JSON 输出结果 |
| `smj benchmark` | `--debug` | 出错时打印完整 traceback |
| `smj pdos` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj pdos` | `-q`, `--quiet` | 不打印进度信息 |
| `smj pdos` | `--json` | 以 JSON 输出结果 |
| `smj pdos` | `--debug` | 出错时打印完整 traceback |
| `smj pdos` | `--fetch` | 先按显式清单从远端整取 mos.aims/alpha.aims/beta.aims（默认回取策略只抓表头，PDOS 需要完整本征向量） |
| `smj pdos` | `run`（必填） | run 目录（含 aims_scf/ 与 aitranss_te/TE.dat） |
| `smj pdos` | `--groups`（必填） | 原子分组，例如 molecule=1-20,left=21-52,right=53-84（1-based） |
| `smj pdos` | `--sigma` | 高斯展宽 σ（eV，默认 0.1） |
| `smj pdos` | `--te` | TE.dat 覆盖（默认 <run>/aitranss_te/TE.dat） |
| `smj pdos` | `-o`, `--output` | 把结果写成 JSON（默认只打印摘要） |
| `smj pdos` | `--plot` | 出 PDOS+T(E) 图（缺省写到 <run>/PDOS.png） |
| `smj plot` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj plot` | `-q`, `--quiet` | 不打印进度信息 |
| `smj plot` | `--json` | 以 JSON 输出结果 |
| `smj plot` | `--debug` | 出错时打印完整 traceback |
| `smj plot` | `inputs` | TE.dat、run 目录或阶段目录（缺省用 -c 配置的 run） |
| `smj plot` | `-o`, `--out` | 输出路径（缺省 <run 目录>/T_E.png；输入为 TE.dat 时用它所在目录） |
| `smj plot` | `--scale` | 纵轴刻度（默认 log） |
| `smj plot` | `--figsize` | 成图尺寸（单条/叠加默认 single；--layout panels 多 panel 缺省 double） |
| `smj plot` | `--formats` | 导出格式，逗号分隔（默认 png,pdf） |
| `smj plot` | `--dpi` | 位图分辨率（默认 600） |
| `smj plot` | `--xlim` | x 轴范围（eV） |
| `smj plot` | `--ylim` | y 轴范围 |
| `smj plot` | `--title` | 图标题（默认无，符合期刊图注习惯） |
| `smj plot` | `--panel` | panel 角标字母，如 a |
| `smj plot` | `--label` | 单条曲线的图例标签（不给则无图例） |
| `smj plot` | `--labels` | 多条曲线叠加时的图例标签（逗号分隔） |
| `smj plot` | `--layout` | 多个 input 时的排布：overlay 同一坐标系叠加（默认）；panels 每个 run 一个 panel（(a)(b)… 角标），缺省写到每个 run 的 junction_analyze/T_E_overlay.png |
| `smj plot` | `--spin` | 自旋通道画法（默认 auto：TE.dat 有 α/β 两列时出双 panel） |
| `smj plot` | `--annotate` | 在图上标注 T(E_F) / G/G0（默认不标，数字以 results.json 为准） |
| `smj plot` | `--no-annotate` | 不标注 T(E_F) / G/G0（兼容旧用法；默认即不标注） |
| `smj review` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj review` | `-q`, `--quiet` | 不打印进度信息 |
| `smj review` | `--json` | 以 JSON 输出结果 |
| `smj review` | `--debug` | 出错时打印完整 traceback |
| `smj review` | `--force` | 覆盖已有复核结果 |
| `smj review` | `--approve` | 手工（重新）登记连接核对（须配合 --who；审计不通过则拒绝） |
| `smj review` | `--who` | 连接核对签署人（写进 connection_check.json） |
| `smj review` | `--stage` | electrode_build 目录（缺省自动定位 run 下的 electrode_build） |
| `smj review` | `--png` | 连接核对图输出路径（缺省 <electrode_build>/connection_check_viz.png） |
| `smj review` | `--tcontrol` | aitranss_te/tcontrol（用于核对表面索引一致性） |
| `smj review` | `--no-figure` | 不出图直接登记（显式声明已看过图；无 matplotlib 时用） |
| `smj review` | `--accept-deviation` | 放宽连接核对相对偏差门槛（如 0.2） |
| `smj review` | `--connection-check`, `--no-connection-check` | 本次复核的连接核对开关：--no-connection-check 关闭（等价 review.connection_check: false，缺记录/指纹失效只降为提示），--connection-check 强制开启；缺省沿用 smj.yaml |
| `smj review` | `--surface-check`, `--no-surface-check` | ==SUPPRESS== |
| `smj review` | `--a2` | ==SUPPRESS== |
| `smj review` | `--no-a2` | ==SUPPRESS== |
| `smj spin` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj spin` | `-q`, `--quiet` | 不打印进度信息 |
| `smj spin` | `--json` | 以 JSON 输出结果 |
| `smj spin` | `--debug` | 出错时打印完整 traceback |
| `smj spin` | `run` | run 目录（缺省用配置里的 run_dir） |
| `smj spin` | `--temperature` | 覆盖积分温度(K)；缺省取 run_spec/transport.temperature |
| `smj audit` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj audit` | `-q`, `--quiet` | 不打印进度信息 |
| `smj audit` | `--json` | 以 JSON 输出结果 |
| `smj audit` | `--debug` | 出错时打印完整 traceback |
| `smj verify` | `-q`, `--quiet` | 不打印进度信息 |
| `smj verify` | `--json` | 以 JSON 输出结果 |
| `smj verify` | `--debug` | 出错时打印完整 traceback |
| `smj verify` | `--metamorphic` | 额外评估 metamorphic/dataset.yaml 里的蜕变关系 |
| `smj verify` | `--dataset` | 蜕变关系数据集路径（默认 metamorphic/dataset.yaml） |
| `smj lead-fc` | `-q`, `--quiet` | 不打印进度信息 |
| `smj lead-fc` | `--json` | 以 JSON 输出结果 |
| `smj lead-fc` | `--debug` | 出错时打印完整 traceback |
| `smj lead-fc` | `--show` | 打印资产身份（默认动作） |
| `smj lead-fc` | `--export` | 把资产复制到 DIR（生成 lead_fc.npy + lead_fc.json） |
| `smj thermal-compare` | `-q`, `--quiet` | 不打印进度信息 |
| `smj thermal-compare` | `--json` | 以 JSON 输出结果 |
| `smj thermal-compare` | `--debug` | 出错时打印完整 traceback |
| `smj thermal-compare` | `paths`（必填） | run 目录、其父目录（扫一层）或 thermal.json |
| `smj thermal-compare` | `--out` | 把 markdown 表写到文件（默认打印到 stdout） |
| `smj thermal-compare` | `--strict` | 协议不一致时返回非零退出码 |
| `smj siesta-kconv` | `-q`, `--quiet` | 不打印进度信息 |
| `smj siesta-kconv` | `--json` | 以 JSON 输出结果 |
| `smj siesta-kconv` | `--debug` | 出错时打印完整 traceback |
| `smj siesta-kconv` | `base`（必填） | 较粗 k 网格的 run 目录或 results.json |
| `smj siesta-kconv` | `refined`（必填） | 较密 k 网格的 run 目录或 results.json |
| `smj siesta-kconv` | `--tolerance` | 允许的 \|ΔG/G\|（默认 0.01，即 1%%） |
| `smj siesta-kconv` | `--out` | 把 markdown 表写到文件 |
| `smj siesta-kconv` | `--json-out` | 把比较结果写到 JSON（报告据此升级判定） |
| `smj siesta-kconv` | `--strict` | 未通过容差时返回非零退出码 |
| `smj contacts` | — | 子命令: `contacts plan`, `contacts compare` |
| `smj contacts plan` | `-c`, `--config` | 配置文件路径（默认 smj.yaml） |
| `smj contacts plan` | `-q`, `--quiet` | 不打印进度信息 |
| `smj contacts plan` | `--json` | 以 JSON 输出结果 |
| `smj contacts plan` | `--debug` | 出错时打印完整 traceback |
| `smj contacts plan` | `--motif`（必填） | 接触 motif：flat/adatom/trimer/pyramid |
| `smj contacts plan` | `--height`（必填） | 锚点高度（Å），逗号分隔 |
| `smj contacts plan` | `--site` | 仅 flat 有效：top/bridge/fcc/hcp（缺省 top） |
| `smj contacts plan` | `--side` | 改哪一侧（默认 both：右电极镜像左电极） |
| `smj contacts plan` | `-o`, `--out` | 输出目录（默认 scan/） |
| `smj contacts plan` | `--max-variants` | 变体上限（默认 32；每个变体是一次完整链） |
| `smj contacts compare` | `-q`, `--quiet` | 不打印进度信息 |
| `smj contacts compare` | `--json` | 以 JSON 输出结果 |
| `smj contacts compare` | `--debug` | 出错时打印完整 traceback |
| `smj contacts compare` | `paths`（必填） | scan.json 或 run 目录 |
| `smj contacts compare` | `--out` | 把 markdown 表写到文件（默认打印到 stdout） |
| `smj contacts compare` | `--json-out` | 把对照结果写到 JSON |
| `smj electrode-compare` | `-q`, `--quiet` | 不打印进度信息 |
| `smj electrode-compare` | `--json` | 以 JSON 输出结果 |
| `smj electrode-compare` | `--debug` | 出错时打印完整 traceback |
| `smj electrode-compare` | `finite`（必填） | 有限簇电极 run 目录或 junction_analyze/results.json |
| `smj electrode-compare` | `semi`（必填） | 半无限电极 run 目录或 junction_analyze/results.json |
| `smj electrode-compare` | `--out` | 把 markdown 表写到文件（默认打印到 stdout） |
| `smj electrode-compare` | `--json-out` | 把比较结果写到 JSON |
| `smj electrode-compare` | `--strict` | 仅在“仅定性”时返回非零退出码 |

## 2. 配置默认值（``RunConfig``）

由 `dataclasses.fields` 生成；`<必填>` 表示没有默认值（yaml 里必须给）。

| 字段 | 默认值 |
|---|---|
| run.name | null |
| run.dir | . |
| run.mode | slurm-ssh |
| run.clean | false |
| run.keep_going | false |
| molecule.xyz | null |
| molecule.charge | 0 |
| molecule.multiplicity | 1 |
| molecule.initial_moments | null |
| molecule.fixed_spin_moment | null |
| molecule.broken_symmetry | false |
| molecule.method | b3lyp |
| molecule.basis | 6-31g(d) |
| molecule.family | null |
| molecule.opt_engine | aims |
| molecule.opt_functional | pbe |
| molecule.opt_basis | light |
| molecule.opt_force_threshold | 1.e-2 |
| molecule.stable_check | false |
| molecule.route_extra | — |
| molecule.basis_file | null |
| molecule.freq | true |
| electrode.au_per_electrode | 30 |
| electrode.left_anchor | S |
| electrode.right_anchor | S |
| electrode.au_tip_distance | 2.35 |
| electrode.anchor_au_s_target | null |
| electrode.pin_contact | false |
| electrode.tip_direction | open_face（可选 axis / lone_pair / sandwich） |
| electrode.strip_thiol_h | null |
| electrode.vdw | true |
| electrode.nlayers | null |
| electrode.source | library |
| electrode.library_dir | null |
| electrode.library_cluster | fcc111.au.clusters.37_atoms/fcc111.cluster.natoms37.x1.aims |
| electrode.element | Au |
| electrode.a_lattice | null |
| electrode.relax | false |
| electrode.relax_force_threshold | 1.e-2 |
| electrode.relax_freeze | backplane |
| transport.backend | aitranss |
| transport.temperature | 300.0 |
| transport.energy_window | (-2.0, 0.005, 2.0) |
| transport.energy_window_unit | eV |
| transport.ener | null |
| transport.estep | null |
| transport.eend | null |
| transport.require_te_out | true |
| transport.allow_single_channel | false |
| transport.extra_outputs | () |
| transport.occupation_width | 0.01 |
| transport.charge_mix_param | 0.2 |
| transport.n_max_pulay | 10 |
| thermal.enabled | false |
| thermal.temperature_K | null |
| thermal.lead_fc | auto |
| thermal.electrode.a_lattice | 4.07823 |
| thermal.electrode.in_plane | (3, 3) |
| thermal.electrode.layers | 4 |
| thermal.electrode.device_layers | 2 |
| thermal.electrode.vacuum | 20.0 |
| thermal.electrode.au_s_distance | 2.35 |
| thermal.electrode.gap | 8.4 |
| thermal.electrode.element | Au |
| thermal.electrode.anchor_element | S |
| thermal.electrode.strip_thiol_h | true |
| thermal.electrode.freeze_outer_layers | 1 |
| thermal.fc.displacement | 0.01 |
| thermal.fc.cutoff | null |
| thermal.fc.array_parallel | 8 |
| thermal.fc.array_time_limit | 06:00:00 |
| thermal.fc.memory | 12G |
| thermal.fc.sc_accuracy_forces | 5E-3 |
| thermal.fc.relax_force_threshold | 1.e-2 |
| thermal.fc.k_grid | (3, 3, 1) |
| thermal.negf.eta_meV | 0.05 |
| thermal.negf.energy_step_meV | 0.05 |
| thermal.negf.band_top_meV | 19.5 |
| siesta | {} |
| cluster.host | null |
| cluster.user | null |
| cluster.port | 22 |
| cluster.key | null |
| cluster.remote_root | null |
| cluster.partition | null |
| cluster.ntasks | null |
| cluster.gres | null |
| cluster.account | null |
| cluster.qos | null |
| cluster.species_dir | null |
| cluster.time_limit | null |
| cluster.mem | null |
| cluster.poll_seconds | 60.0 |
| cluster.timeout_hours | 6.0 |
| cluster.env | {} |
| paths.templates | null |
| paths.species_defaults | null |
| provenance.max_hash_bytes | 134217728 |
| review.connection_check | true |
| review.connection_check_deviation | 0.15 |
| review.auto_connection_check | true |
| review.accept_deviation | null |
| review.require_two_sides | false |
| source | null |
| warnings | [] |

## 3. 阶段与产物

产物相对 `<run>/<stage>/`；脚本名为远端作业脚本（`sub_*.sh`）。

| 链 | 阶段 | 依赖 | 远端提交 | 脚本 | 产物 |
|---|---|---|---|---|---|
| A 链 | `molecule_opt` | — | 是 | `sub_aims.sh` | aims.out, geometry.in, control.in, sub_aims.sh, input_summary.json, opt.xyz, mol.log, gaussian_summary.json, mol.gjf, sub_g16.sh |
| A 链 | `aims_tip_relax` | molecule_opt | 是 | `sub_aims.sh` | geometry.in.next_step |
| A 链 | `electrode_build` | aims_tip_relax | 否 | — | geometry.in, electrode_metadata.json |
| A 链（遗留） | `au_relax` | electrode_build | 是 | `sub_aims.sh` | aims.out |
| A 链 | `aims_scf` | electrode_build | 是 | `sub_aims.sh` | aims.out, basis-indices.out, omat.aims, mos.aims |
| A 链 | `aitranss_te` | aims_scf | 是 | `sub_te.sh` | TE.dat |
| A 链 | `junction_analyze` | aitranss_te | 否 | — | results.json |
| 热导 | `thermal_device` | molecule_opt | 否 | — | geometry.in, device_metadata.json |
| 热导 | `thermal_relax` | thermal_device | 是 | `sub_thermal_relax.sh` | aims.out, geometry.in.next_step |
| 热导 | `thermal_fc` | thermal_relax | 是 | `sub_thermal_fc.sh` | displacements.json, force_constants.npy, fc_summary.json |
| 热导 | `thermal_analyze` | thermal_fc | 否 | — | thermal.json, environment.json |
| SIESTA | `molecule_opt` | — | 是 | `sub_siesta.sh` | opt.xyz, molecule.json |
| SIESTA | `siesta_electrode` | — | 是 | `sub_siesta.sh` | electrode.HSX, electrode.TSDE, electrode.json |
| SIESTA | `siesta_junction_relax` | molecule_opt, siesta_electrode | 是 | `sub_siesta.sh` | final_geometry.json, contacts.json, relax.json |
| SIESTA | `transiesta_scf` | siesta_electrode, siesta_junction_relax | 是 | `sub_siesta.sh` | device.TS.HSX, device.TSDE, scf.json |
| SIESTA | `tbtrans_te` | siesta_electrode, transiesta_scf | 是 | `sub_siesta.sh` | transmission.tsv, spectrum.json |
| SIESTA | `junction_analyze` | tbtrans_te | 否 | — | results.json, T_E.png |

## 4. 判据注册表（``smj.junction.criteria``）

`gate=error` 判失败，`gate=warn` 只给提示；`emitter` 说明该判据由谁发射：`run_criteria`（`evaluate_run_criteria`）、`validate`（`validate_junction_run` / 声子检查）、`stage_collect`（阶段 collect 闸门）、`manual`（需人工判读）；`KNOWN_GAPS`（无标定来源、暂列豁免的 physical 判据；2026-12-12 已清零，新增无源 physical 即 lint 失败）：

—（无）

| 判据 | 类别 | gate | 发射器 | 已实现 | 来源 DOI | 说明 |
|---|---|---|---|---|---|---|
| `gaussian_no_imaginary` | physical | error | validate | 是 | 10.1016/j.chemphys.2005.05.032 | 虚频判据源为项目既定口径(任务卡 §3); 低频噪声阈值仍无源, 见 KNOWN_GAPS |
| `scf_converged` | engineering | error | validate | 是 | — | FHI-aims 自洽收敛标记(程序语义) |
| `te_present` | engineering | error | run_criteria | 是 | — | transmission 产物存在性(程序语义); 缺失或不可解析时物理判据无法评估, 不得判 passed |
| `grid_independence` | physical | warn | manual | 是 | 10.1016/j.chemphys.2005.05.032 | 抽稀后 L0/L1/L2 相对变化 <1%(任务卡 §5.1.3); 本会话实测 <=0.09% |
| `electrodes_disjoint` | engineering | error | stage_collect | 是 | — | aitranss 语义: 左右电极共享原子即终止(trans.f); 见 P0-4 |
| `au_s_bond` | physical | warn | validate | 是 | 10.1016/j.susc.2009.01.022 | 实验锚点 Jackson 2009 2.42+-0.02 -> 带 [2.40, 2.44](2.44=2.42+0.02; 旧上端 2.49 无一手源)。Thygesen 2005 §V.2 的 d(Au-S)=2.40 A 是**采用 Stokbro 2003** 的模型输入("in accordance with Ref. 48"), 不是该文结论。锚点为表面吸附相、非电极-分子-电极结, 故仅方向性(低配位单 Au 顶位/桥位、金字塔配位都可偏离, 偏离只提示不阻断); 仅适用于 S 为锚的去质子硫醇盐；-SCH3 等硫醚的 S–Au 是配位接触，N/Se 等非 S 锚只报接触距离，均不适用 |
| `t_ef_resonance_attribution` | physical | warn | run_criteria | 是 | 10.1016/j.chemphys.2005.05.032 | E_F±1.0 eV 内的显著透射峰按族归因(见 EXPECTED_RESONANCE): 无峰 -> pass; 峰落在预期通道侧且 \|ΔE\|∈[0.15,1.0] eV -> pass(物理信号已归因); 侧别不符/距 E_F 过近/通道未知 -> warn(需解释)。0.15 eV 下限取 PBE 半局域能级误差量级 0.1-0.3 eV(Gulyaev 2026), 不是"允许的物理共振距离"; 该文最近峰恰在 -1.0 eV(余量为 0), 且 PBE 会把峰系统性推向 E_F(本管线 BDT -0.339 eV), 故不要求峰位复现文献值 |
| `g_in_theory_band` | physical | warn | run_criteria | 是 | 10.1016/j.chemphys.2005.05.032 | **派生包络**(非原文区间): 0.1 G0 的 1/3-4 倍 = [0.033, 0.4]; 原文同时承认 BDT 理论电导比实验高 2-3 个数量级, 故只检验"是否落在 DFT-NEGF 理论族内", 不复现实验。2026-11-15: 因派生故 gate 由 error 降为 warn(派生量不足以否证 H0) |
| `seebeck_sign` | physical | error | run_criteria | 是 | 10.1126/science.1137149 | Reddy 2007 +8.7+-2.1 与 Lee 2014 +7.4+-0.5 同号为正 -> 铁律判据 |
| `te_window_covers_efermi` | physical | error | run_criteria | 是 | — | 2026-11-20 复核 P1-2: TE.dat 的 E-E_F 必须跨 0(min<=0<=max)。整窗落在 E_F 一侧时费米窗权重全在同一侧, L0/L1/L2 不是 E_F 处展开, S 无物理意义 -> failed |
| `te_thermal_window_coverage` | engineering | error | run_criteria | 是 | — | 2026-11-20 复审 P1-1: 窗口跨 0 还不够 —— 覆盖权重 f(E_min)-f(E_max) 也必须 ≥0.95(≈ E_F ±3.66 kBT)。窄窗(实测 [-0.025,+0.001] eV, 覆盖 0.234)下截窗积分仍给出数, 但 G 被低估(~4x)、S 的符号可被端点带偏; 这是数值约定而非物理常数。2026-12-12: 按 fix-plan-2026-11-20-r2 的先例改为 engineering(免源、不编 DOI); 未过仍按"证据不足"(missing)归约 inconclusive, 不写成否证 H0 |
| `te_fermi_quadrature` | engineering | error | run_criteria | 是 | — | 2026-11-21 复审 R1: 覆盖判据只看端点, 与网格密度无关。E_F 附近网格不足以分辨费米窗时, 梯形求积把权重积分低估(实测 12 点/0.2 eV 步长: 比值 0.577、一阶矩 -1.96 kBT), 常数谱也报出 S=+169 uV/K。要求 权重积分/精确覆盖 >=0.95 且 \|一阶矩\| <=0.25 kBT; 这是数值约定而非物理常数。2026-12-12: 按 fix-plan-2026-11-20-r2 的先例改为 engineering(免源、不编 DOI); 未过仍按"证据不足"(missing)归约 inconclusive, 不写成否证 H0 |
| `k_e_zt_order` | engineering | warn | run_criteria | 是 | — | 2026-11-20 复核 R12: 评估器确实会 emit 该判据(κe≥0 与 ZT 量级常识), 原元数据写 implemented=False 与行为不符, 已改正。κe≥0、ZT≥0 是热力学/输运量的非负一致性约定, 没有可引的一手实验; 2026-12-12 改为 engineering, 不再列 KNOWN_GAPS(不把量纲自洽写成物理闸门) |
| `spin_channel_consistency` | engineering | error | run_criteria | 是 | — | 2026-11-21 批 B (S2): results.json 的 spin 块必须与总输运口径自洽 —— g_over_g0_total == 0.5*(L0α+L0β)（相对 1e-9），且 S_total == (L0α·Sα+L0β·Sβ)/(L0α+L0β)（相对 1e-6）。不自洽说明分通道积分与总口径脱节，或 results.json 被改坏；这是程序语义(engineering)，说明"分通道数不可信"，不构成对 H0 的否证 |
| `ph_transmission_present` | engineering | error | validate | 是 | — | thermal.json 及其 spectrum 段存在且可解析(程序语义); 缺失时其余九条无法评估, 不得判 passed。刻意不含 te 字样 |
| `ph_relax_converged` | engineering | error | validate | 是 | — | 力常数精度的上游闸门: thermal_relax 的 max\|F\| <= 1e-2 eV/A, 且 control.in 里 sc_accuracy_forces 已显式设置。几何没收敛时后面 6N 个位移全部白算, 不能用 scf_converged 顶替(后者只管 SCF 残差) |
| `ph_band_top_zero` | physical | error | validate | 是 | 10.1103/PhysRevB.8.3493 | Au 声子带顶 4.71 THz = 19.5 meV(全 BZ 最高)之上不许有透射: 须有带顶以上采样，且 T_ph(hw > 带顶) ≤ 1e-6。分子内 100-400 meV 高频模在带顶之上弹性透射严格为零, 若出现非零值是电极 FC 或自能接错了(不是物理) |
| `ph_quantum_bound` | physical | error | validate | 是 | 10.1038/35010065 | 每个传输通道最多贡献 G_Q(T)。默认三通道协议采用 G_ph ≤ 3*G_Q(T)，多模电极须根据全谱传输通道数及横向归一化选取上限。 |
| `ph_acoustic_limit` | physical | error | validate | 是 | 10.1038/35010065 | T_ph(w->0) <= 3(**k 平均口径**)。Gamma 点折叠的 3x3 超胞里三条声学支给 3, 不是 3*N_k; 若求和未除 N_k 会得 3*9=27, 这条就是抓它的。物理上限: 每个声学支在 w->0 恰好 1 |
| `ph_asr_residual` | engineering | warn | validate | 是 | — | 对三个刚性平移方向，完整器件行与互易输运分区的投影前相对残差都须 ≤ 1e-3。输运分区只保留器件到主层的接触耦合。缺分区证据时标记为未定。 |
| `ph_fc_symmetry` | engineering | warn | validate | 是 | — | 力常数对称性 \|\|K-K^T\|\|/\|\|K\|\| < 5%。中心差分与有限收敛的力应当对称; 明显不对称说明力噪声大或正负位移没配对 |
| `ph_imaginary_modes` | physical | warn | validate | 是 | 10.1103/PhysRevB.96.245419 | 器件区动力学矩阵不得有 < -10 cm^-1 的虚频(-10 cm^-1 是数值噪声容限, 见调研报告 §6 陷阱④)。有虚频说明构型不稳, 该 run 只能inconclusive: 热导数值仍报, 但不作为定量结论 |
| `ph_lead_cell_match` | engineering | error | validate | 是 | — | 冻结 lead FC 的面内胞(n_atoms_per_layer/in_plane/a_lattice)必须与本次器件配置一致; 不一致时自能来自另一套几何, G_ph 无意义 |
| `ph_grid_independence` | engineering | warn | validate | 是 | — | 能量网格步长减半后 G_ph 相对变化 < 5%(声子侧对应电子链的 grid_independence)。只对同一 force_constants.npy 重算, 不重跑 DFT。(D14, 2026-11-25) 门限由 1% 重标为 5%: 本方法的被积函数在峰宽~eta 上求和, 梯形积分的求积噪声实测在 2.0%-2.5%(eta=0.05/0.1/0.2/0.3 meV 各测一遍均如此), 与 1% 门限同量级, 加密网格压不下去; 真正的收敛控制量是 eta 而不是步长 |

## 5. 阶段序、状态与退出码

阶段序（`smj run` 按此推进）：

- A 链: `molecule_opt` → `aims_tip_relax` → `electrode_build` → `aims_scf` → `aitranss_te` → `junction_analyze`
- SIESTA 链: `molecule_opt` → `siesta_electrode` → `siesta_junction_relax` → `transiesta_scf` → `tbtrans_te` → `junction_analyze`
- 热导链（`smj thermal`）: `thermal_device` → `thermal_relax` → `thermal_fc` → `thermal_analyze`
- 可选阶段: `molecule_dscf`（依赖 `molecule_opt`）
- 遗留阶段: `au_relax`
- 远端阶段: `molecule_opt` → `aims_tip_relax` → `aims_scf` → `aitranss_te`
- 本地阶段: `electrode_build` → `junction_analyze`

状态：

- 全部状态: `pending` → `prepared` → `submitted` → `submit_unknown` → `waiting` → `finished` → `failed` → `collected` → `skipped`
- 视为完成: `finished` → `collected` → `skipped`

| 退出码 | 含义 |
|---|---|
| 0 | 成功 |
| 1 | 失败/被阻断 |
| 2 | 仍有作业在跑（waiting 超时） |
