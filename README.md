# smj — 单分子结输运计算链

> 从**分子结构**到**透射谱**的端到端自动化：FHI-aims 分子优化 → 加针尖/弛豫 → 构建电极 →
> FHI-aims 静态 SCF → aitranss 透射 → Landauer 分析。整链可一把跑完，也可**逐阶段独立运行**；
> 每个阶段的输入/产物落在 `<run.dir>/<run.name>/<stage>/`，状态机在 `state.json` 里可查、可恢复。

零偏压电子输运也可选 SIESTA 5.4.2 / TranSIESTA（`pip install -e ".[siesta]"`）：
[六阶段说明](docs/siesta-zero-bias-transport-design.md) ·
[示例配置](demo/siesta-au111/smj.yaml) ·
[验证记录](docs/validation-siesta-2026-11-27.md) ·
[k 点验证](docs/validation-siesta-kconv-2026-11-28.md)

发行名 `smj-toolkit`，import 名 `smj`，命令行 `smj`。它是 AgenticDFT 主仓 SMJ 链的独立打包；
自 0.2.2 起 junction 内核（`src/smj/junction/`）由**本仓维护**，与主仓的契约从「代码同源」改为
「结果同源」：来源与本地变更史记在 `PROVENANCE.json`，数值一致性由 `demo/demo-reference.json`
与 `scripts/crosscheck_agenticdft.py` 守。

**目录**：[概述](#1-概述) · [已验证体系](#2-已验证体系) · [安装](#3-安装与自检) · [快速开始](#4-快速开始) ·
[逐阶段运行](#5-逐阶段运行) · [配置](#6-配置参考) · [运行模式](#7-运行模式与离线演练) ·
[目录布局](#8-run-目录布局) · [附带功能](#9-附带功能) · [声子热导](#10-声子热导) ·
[上游关系](#11-与上游-agenticdft-的关系) · [已知限制](#12-已知限制) · [故障排查](#13-故障排查)

## 1. 概述

### 1.1 定位与边界

| | |
|---|---|
| 输入 | 分子 `.xyz`（锚定原子默认硫醇 -SH 的 S，也支持 `-SCH3` 等硫醚，或 N/Se 等任意元素符号 / 1-based 序号指定锚）+ 电极/锚点/输运窗口参数（`smj.yaml`） |
| 输出 | `TE.dat`（透射谱）、`results.json`（`log10_G_over_G0_like`、`S_uV_per_K`、`k_e_pW_per_K`、`ZT_electronic`）；`smj report` 另生成 `manifest.json`、`report.md` 与判定（`manifest.verdict`） |
| 适用 | 单分子结 / 分子电子学：fcc(111) 电极（默认且已完整验证 Au(111)）间硫醇/硫醚及杂原子（N/Se 等）锚定分子的电输运与热电 |
| 不承诺 | 自带 Gaussian/FHI-aims/aitranss；自动替人选方法/基组/锚点；替代人工结构确认；把 20 Au/侧与 Au60 口径混比；**自动加对照臂/敏感性计算（pinned、变锚定、变团簇、空结等）——这些只在用户明确要求时跑** |

### 1.2 六阶段链

```text
molecule.xyz
  └─ molecule_opt      FHI-aims PBE/light 分子优化      → opt.xyz
      └─ aims_tip_relax  加电极金属 tip（默认 Au）+ 全原子弛豫 → geometry.in.next_step
          └─ electrode_build  构建电极：把每个 tip 扩展为完整 fcc(111) 团簇（默认 Au(111)）→ geometry.in + electrode_metadata.json
              └─ aims_scf     FHI-aims 静态 SCF      → aims.out / mos.aims
                  └─ aitranss_te  aitranss 透射      → TE.dat
                      └─ junction_analyze  Landauer  → results.json
```

- **阶段名**：首段规范名 `molecule_opt`（旧名 `gaussian_opt` 仍可作别名），建结阶段规范名
  `electrode_build`（旧名 `au60_build` / `au20_build` 可作别名）。旧 run 的旧目录名由
  `RunLayout` / `RunState` 回退读取，报告按新名展示；新 run 一律写新名。
- **`au_relax` 已从主链移除**：结几何在 `electrode_build` 后即冻结，SCF/输运不再弛豫；
  该阶段模块仅供旧 run 或显式 `smj stage au_relax ...` 兼容。

### 1.3 分子优化与几何检查

`molecule_opt` 的引擎由 `molecule.opt_engine` 选择：默认 `aims`（FHI-aims PBE/light，与
tip/SCF 同一软件栈）；`gaussian` 保留旧口径（B3LYP/6-31G(d)，需 Gaussian 16 许可）。两种引擎
产物契约相同：`opt.xyz` 供 `aims_tip_relax` 消费。

- collect 是 fail-closed 的：aims 分支要求日志出现 `Present geometry is converged`（弛豫达到
  步数上限时 FHI-aims 也会正常退出并写 `geometry.in.next_step`，所以「有 Have a nice day」
  不等于收敛）；SCF 未收敛直接拒绝。
- 两种引擎都要过 `smj.checks` 的几何合理性检查（最近原子对 ≥0.7 Å；重原子键消失、孤立原子
  拒绝；含 H 键消失（质子迁移）只警告）；优化后的最大力、HOMO/LUMO/gap 写进 `results.json`。
- 弛豫的 SCF 精度显式写进 `control.in`：`sc_accuracy_rho 1E-5`、`sc_accuracy_eev 1E-3`、
  `sc_accuracy_etot 1E-6`、`sc_accuracy_forces 5E-3` eV/Å、`sc_iter_limit 1000`——旧模板
  靠 FHI-aims 自动默认，力的精度是 `not_checked`。
- 开壳层写 `spin collinear` + `fixed_spin_moment = M−1`（=2S，不是多重度）固定总自旋；
  `molecule.initial_moments` 按 1-based 原子序号给初猜（collinear 下缺失会在 notes 警告），
  结级阶段按分子前缀映射。`molecule.fixed_spin_moment: false` 不写约束行（只留 spin 与初猜），
  用于「释放约束后的解」对照。非零 `molecule.charge` 把总电荷均分成 per-atom `initial_charge`
  写进 `geometry.in`（FHI-aims 要求 `charge` 等于该行之和；集群 221103 不认
  `override_initial_charge_check`，会 parse_control 停算）。
- FHI-aims 分支仍不做虚频检查（无现成一键 freq）。

### 1.4 辅助筛选命令

| 命令 | 用途 |
|---|---|
| `smj conformers --smiles "Sc1ccc(S)cc1"` | ETKDGv3 + MMFF94s 构象粗筛（能量排序 + 重原子骨架 RMSD 去重），top-k 各跑一次下游链再比较；MMFF94s 只粗筛，不是电子结构判据 |
| `smj variants --xyz molecule.xyz` | 派生 `thiolate`（去 S–H、电荷 −1/个）与 `aucap`（S–H 的 H 换成沿原方向的 Au）两条化学态对照臂 + `variants.json`；比较 C–S 键长、gap 与锚–Au 接触几何 |
| `smj species --dir <species_dir>` | 读 species 文件头声明的档位与基组规模、记录逐文件 sha256；`molecule_opt` 的 `species.json` 进 `results.json.species`，标签与实际档位不一致时告警 |
| `smj ensemble --smiles ... --dir ensemble/` | top-k 构象排成批处理（每构象一个隔离 `--run-dir`），`--report` 给 gap / 最大力的极差 |

## 2. 已验证体系

### 2.1 电子链（0.2.0，FHI-aims + aitranss，Slurm 集群）

三套真实体系跑通全链，数值与耗时见 [`docs/validation-0.2.0.md`](docs/validation-0.2.0.md)：

| 体系 | 锚定化学 | 结原子数 | 每侧 Au | G/G0 (L0) | 物理判定 |
|---|---|---|---|---|---|
| 1,4-benzenedithiol (BDT) | 硫醇盐 | 86 | 37 | 0.279 | passed（HOMO 峰 −0.34 eV 已归因） |
| azulene-2,6-dithiol (AZ) | 硫醇盐 | 92 | 37 | 0.381 | passed（HOMO 峰 −0.18 eV 已归因） |
| 2CN-656-4-thiomethylphenyl | 硫醚 | 128 | 37 | 0.00132 | passed（LUMO 峰 +0.24 eV 自洽归因） |

三套的工程判定均通过（SCF 收敛、TE 数据完整、阶段哈希闭环、连接核对有效）。2026-11-15 起，
E_F±1.0 eV 内的透射峰不再直接判 `inconclusive`，而是按族预期通道归因
（`t_ef_resonance_attribution`）；BDT 族判据只对标定族生效，AZ/2CN 不做该族比对。

### 2.2 SIESTA/TranSIESTA 零偏压路线（0.3.0，2026-11-27/28，gpu1）

同样平坦 Au(111) 接触下贯通六阶段，工程判定都通过，物理判定仍是 `inconclusive`；横向 k
收敛只在 ppd 上成立，详见 [`docs/validation-0.3.0.md`](docs/validation-0.3.0.md)：

| 体系 | 锚定 | 横向 k（G/G0） | 判定 |
|---|---|---|---|
| bipyridine (bpy) | N / N | 3×3 1.814e-3 → 5×5 2.229e-3 → 7×7* 2.355e-3 | 工程 passed；数值 **failed**（+22.9%/+5.6%）；物理 inconclusive |
| p-phenylenediamine (ppd) | N / N | 3×3 0.4440 → 5×5 0.4408 | 工程 passed；数值 passed（−0.73%）；物理 inconclusive |

`*` 7×7 复用 5×5 的器件 SCF、只跑 TBtrans。5×5 的 Mulliken 屏蔽通过（最外两层 |Δq|<10⁻³ e）。
SIESTA 侧 FDF 未启用色散，接触几何不能与 AIMS 的 TS-vdW 口径直接互比；bpy 的 3×3/5×5
只能视为未收敛。

## 3. 安装与自检

要求 **Python ≥ 3.10**；运行时依赖只有 **PyYAML** 与 **numpy**。发布包已在 Ubuntu 26.04 /
Python 3.14.4 上完成 wheel 与 sdist 的用户视角安装冒烟（`smj verify` / `init` / `plan`）；
CI 矩阵覆盖 Python 3.10–3.14（Ubuntu）与 3.12–3.14（Windows）。

```bash
# 源码可编辑安装（在仓库根执行；pyproject.toml 在根，源码在 src/）
python -m pip install -e .

# 或构建 wheel 后安装（产物在 dist/）
python scripts/gen_junction_provenance.py      # 先刷新内核台账（PROVENANCE.json 随 wheel 分发）
python scripts/build_wheel.py --check          # 只用标准库；--check 按 RECORD 校验
python -m pip install dist/smj_toolkit-0.4.3-py3-none-any.whl
```

可选依赖：`.[plot]`（matplotlib，T(E) 出图与连接核对图）、`.[dev]`（pytest）、`.[siesta]`
（SIESTA/TranSIESTA 路线）、`.[all]`。

```bash
smj --help
smj verify      # Python/PyYAML/numpy、junction 内核、模板、阶段模块（按当前 STAGE_ORDER）

# 仓库级一致性检查（CI 同款，改内核/demo 前后各跑一次）
python scripts/gen_junction_provenance.py --check   # PROVENANCE.json 的 sha256 台账（repo_commit 不参与比对）
python scripts/gen_demo_reference.py --check        # demo 谱的数值基线（G/G0、S、k_e、ZT）
```

## 4. 快速开始

```bash
# 0) 建一个工作目录，把 molecule.xyz 放进去（init 只写配置，不复制/生成结构）
mkdir smj-demo && cd smj-demo

# 1) 生成配置骨架（默认 dry-run，不提交任何作业）
smj init . --name demo --xyz molecule.xyz --mode dry-run

# 2) 编辑 ./smj.yaml：分子路径、电极参数；真跑时补 cluster 段
#    默认 electrode.source: library，需要 FHI-aims 的 electrodes.library
#    （用 electrode.library_dir 指向它，或写 source: builtin 回退到自建电极）

smj plan                            # 3) 六阶段计划、依赖与当前状态
smj stage molecule_opt --prepare    # 4) 只生成第一阶段输入，人工检查
smj run --dry-run                   # 5) 干跑整链：逐阶段 prepare，不提交
```

配置在 `./smj.yaml`，run 目录是 `./demo/`（`run.dir=.`、`run.name=demo`，即
`<run.dir>/<run.name>/`）。`dry-run` 的终点是 `prepared`：它**不会**伪造 `mol.log`/`opt.xyz`
让整链看起来跑通，所以整链干跑会停在需要上游产物的下一阶段（该阶段标 `failed`，阻塞原因写进
note，`smj run` 退出码 1）——这是刻意的 fail-closed 语义，不是缺陷。

真跑时把 `run.mode` 改成 `slurm-ssh`，补齐 `cluster.host/partition` 与 `cluster.env`，然后：

```bash
smj preflight                       # 提交前检查
smj run                             # 整链
smj run --from aims_scf --to aitranss_te   # 或从某阶段续跑 / 跑到某阶段
```

## 5. 逐阶段运行

阶段之间只通过文件耦合：每个阶段读上游 stage 目录里的约定文件，覆盖参数优先。因此任意阶段都
可以单独 `--prepare` / `--submit` / `--wait` / `--collect`。下表省略 `-c <path>`（默认读当前
目录的 `smj.yaml`）；`--run` 在 `dry-run` 模式下只 prepare。

| 阶段 | 默认输入 | 主要产物 | 需提交？ | 示例命令 |
|---|---|---|---|---|
| `molecule_opt` | `molecule.xyz`（或 `--xyz`） | 默认（aims）：`geometry.in`、`control.in`、`sub_aims.sh`、`input_summary.json`，collect 后 `aims.out`、`opt.xyz`；gaussian：`mol.gjf`、`sub_g16.sh`，collect 后 `mol.log`、`opt.xyz`、`gaussian_summary.json` | 是（FHI-aims 或 Gaussian） | `smj stage molecule_opt --run --xyz molecule.xyz` |
| `aims_tip_relax` | `molecule_opt/opt.xyz`（或 `--geometry`） | `geometry.in`、`control.in`、`sub_aims.sh`；collect 后 `geometry.in.next_step` | 是（FHI-aims） | `smj stage aims_tip_relax --run --geometry molecule_opt/opt.xyz` |
| `electrode_build` | `aims_tip_relax/geometry.in.next_step`（或 `--geometry`） | `geometry.in`、`electrode_metadata.json`（电极元素/构建方式/背层索引/库团簇来源）；tip 扩展为完整团簇，S–金属距离/角度沿用弛豫结果 | **否**（本地） | `smj stage electrode_build --run --geometry aims_tip_relax/geometry.in.next_step` |
| `aims_scf` | `electrode_build/geometry.in`（或 `--geometry`） | `control.in`、`sub_aims.sh`；collect 后 `aims.out`、`mos.aims` | 是（FHI-aims） | `smj stage aims_scf --run` |
| `aitranss_te` | `aims_scf/`（或 `--scf-dir`） | `tcontrol`、`sub_te.sh`；collect 后 `TE.dat`、`te.out` | 是（aitranss） | `smj stage aitranss_te --run --scf-dir /path/to/scf` |
| `junction_analyze` | `aitranss_te/TE.dat`（或 `--te`） | `results.json` + 统一版式 `T_E.png`/`T_E.pdf`（无 matplotlib 时跳过图） | **否**（本地） | `smj stage junction_analyze --run --te TE.dat` |

- FHI-aims 阶段还需要 `cluster.species_dir` 或 `paths.species_defaults` 指向 species 目录；
  缺失时 `prepare` 直接 `StageBlocked`（`smj preflight` 也会报 error）。
- `--geometry` 在三个消费几何的阶段语义不同：`aims_tip_relax` 要**已优化分子的 XYZ**
  （`opt.xyz`），`electrode_build` 与 `aims_scf` 要的是 FHI-aims 几何。
- `aitranss_te` 除 SCF 目录外还要 `electrode_build/electrode_metadata.json`（六个表面索引与
  左右 tip 索引），可用 `--metadata` 覆盖。

### 5.1 电极构建要点

`electrode_build` 的「怎么构建」与「构建什么电极」都由本阶段参数决定：

- **构建方式** `electrode.source`：`library`（默认）用 FHI-aims 自带的 `electrodes.library`
  预定义团簇贴装（手册 §5.3.1 的要求），由 `electrode.library_dir` / `electrode.library_cluster`
  控制（默认 `fcc111.au.clusters.37_atoms/fcc111.cluster.natoms37.x1.aims`）；库文件不进
  wheel，只在 metadata 里记 `sha256` 与相对路径。`electrode.nlayers: null` 取库文件头部
  建议层数。`builtin` 用纯 Python 在本地构建 fcc(111) 三角岛（旧自建路径）。
- **电极元素** `electrode.element`（默认 `Au`）+ `electrode.a_lattice`（默认 `null`）：
  已登记晶格常数 Au/Ag/Cu/Ni/Pt/Pd/Al，其它元素必须显式给 `a_lattice`（2.0–6.0 Å）。
  `aims_tip_relax` 生成的 2 个 tip 也用同一元素，因此 tip–S 距离/角度记录的是该金属的真实接触。
- **一致性**：`source: library` 时库团簇元素必须与 `electrode.element` 一致，否则 fail-closed；
  `builtin` 时每侧原子数由 `electrode.au_per_electrode` 控制（`library` 模式忽略该键）。
- **产物**：非 Au 电极在 metadata 里写 `electrode_element` / `electrode_a_lattice`（默认 Au
  保持旧 metadata 逐字节不变；缺键按 `Au` 处理），SCF/透射/自能/校验/连接核对出图都从
  metadata 读取电极元素。

默认协议是 **tip 全原子弛豫 → 扩展成完整团簇 → 几何冻结**：`electrode.pin_contact: false`
（默认）让 `aims_tip_relax` 的全部原子（分子 + 2 个电极 tip，Au 体系即 56 原子）自由弛豫，
不用 `anchor_au_s_target` 限制金属–S；`electrode_build` 只沿弛豫后的 tip→linker 方向扩展
团簇，不改 S–金属距离/角度。`electrode.relax` / `relax_freeze` 仅为旧 run 或显式重跑
`au_relax` 保留，主链不消费。

### 5.2 输运窗口与判据族

- `transport.energy_window: [起点, 步长, 终点]` 默认 **eV 且相对费米能级**：
  `[-2.0, 0.005, 2.0]` = `E − E_F ∈ [−2, +2] eV`、步长 5 meV（801 点）。`aitranss_te` 在
  prepare 时读 `aims_scf/aims.out` 的 efermi，平移成 `tcontrol` 需要的 Ha 绝对
  `$ener/$estep/$eend`；缺 efermi 直接 `StageBlocked`，不猜。旧配置的 Ha 绝对三元组仍可读
  （跨度 ≤0.1 Ha 且量级 <2 Ha 时按旧口径解释并给迁移提示，或显式写
  `energy_window_unit: Hartree`）；`transport.ener/estep/eend` 仍是 Ha 绝对单分量覆盖
  （优先级最高）。`TE.dat` 第一列是绝对 Hartree，第二列才是 `E−E_F`（eV）。
- `transport.require_te_out`（默认 `true`）要求 `aitranss_te/te.out` 在场——它是 aitranss 主
  输出，缺了无法复核；外部/历史 run 才显式设 `false`。
- `molecule.family` 声明判据标定族（`AZ` = Au-(2,6-azulenedithiol)-Au、`BDT` 等）。BDT 的
  绿带（T(E_F)/G ∈ [0.03, 0.40]、Seebeck 为正）只对 `Au-BDT-Au` 闭壳层作闸门；**族未登记**
  或**开壳层**（`multiplicity > 1`）时两条判据只记录、不作闸门，物理判定回落 `inconclusive`
  （`no_applicable_gate`），不会把别族的包络套到当前体系上（参见 `runs/ttf-release` 复核：
  G=0.2337 G0、S=+10.72 µV/K 落在 BDT 带内，但那是自由基结）。

### 5.3 动作开关

| 开关 | 含义 | 什么时候用 |
|---|---|---|
| `--prepare` | 只生成输入/作业脚本，不提交 | 人工检查 `control.in`、资源申请 |
| `--submit` | 清理残留 → 上传 → `sbatch`，记录 job id | 想让排队与准备分离 |
| `--wait` | 轮询到结束；超时不判失败 | 长作业先退出，稍后回来再等 |
| `--collect` | 回取产物并解析（可单独执行） | 手工跑完/从别处拷回产物后只解析 |
| `--run` | prepare → submit → wait → collect（默认） | 一把梭；本地阶段 = prepare → collect |

覆盖参数只改变**本阶段读哪个文件**，不会改动上游 `state.json`；独立跑出的产物不会自动把上游
阶段标成 `collected`。

```bash
# 只做输入装配，拷到集群手工提交
smj stage aims_scf --prepare --geometry /data/run/electrode_build/geometry.in --config smj.yaml
# 外部已有 TE.dat，只做分析（--te 也可给 aitranss_te 输出目录）
smj stage junction_analyze --run --te /data/te/TE.dat --config smj.yaml
```

## 6. 配置参考

`cluster` 段只在 `run.mode: slurm-ssh` 时必需；`dry-run` / `local` 下可留空。`slurm-ssh`
需要 `host` 和 `partition`。集群工作目录统一为 **`~/smj-runs/<任务名>/<阶段名>`**（例如
`~/smj-runs/tpm-b-rad/aims_scf`），家目录由 SSH 登录账号解析；`cluster.remote_root` 可省略，
已有绝对路径配置须与该账号的 `~/smj-runs` 对应。`run.name` 按「分子简称-异构体或协议」命名，
限 1–40 个 ASCII 字母、数字，词段用单个连字符连接；不同计算使用不同任务名。

```yaml
run:
  name: bdt-trans
  dir: .                 # run 根目录；最终产物在 <dir>/<name>/
  mode: slurm-ssh        # dry-run | local | slurm-ssh
  clean: false           # true 时 prepare 前清空本阶段目录（仅限 run 目录内）
  keep_going: false      # true 时整链遇到失败继续跑后续阶段

cluster:
  host: cluster.example.edu
  user: yourname
  port: 22
  key: ~/.ssh/id_ed25519
  remote_root: ~/smj-runs
  partition: main
  ntasks: 4
  species_dir: /data/software/fhi-aims/species_defaults/defaults_2020/light
  poll_seconds: 60
  timeout_hours: 6
  env:
    aims_bin: /data/software/fhi-aims/bin/aims.221103.scalapack.mpi.x
    aitranss_bin: /data/software/aitranss/aitranss
    mkl_lib: /data/software/intel/mkl/lib/intel64
```

`env` 的键与内核 `junction/inputs.py` 的 `ENV_SPECS` 同源（**区分大小写，请写小写**）：

| 键 | 用途 | 默认 |
|---|---|---|
| `g16root` / `g16_module` | Gaussian 安装根 / module 名 | 空（二选一） |
| `g16_scratch` | Gaussian 本地临时目录 | 本地需配置；Slurm 自动建阶段内临时目录 |
| `g16_mem` / `g16_walltime` / `g16_gres` | Gaussian 内存/墙钟/GRES | `16G` / `01:00:00` / 空 |
| `aims_prefix` / `aims_module` / `aims_bin` / `aims_ld_module` | FHI-aims 定位方式 | 空（三者择一） |
| `aims_mem` / `aims_walltime` / `aims_gpus` | FHI-aims 资源 | `16G` / `02:00:00` / 空 |
| `aitranss_bin` | aitranss 可执行文件 | 空 |
| `mkl_lib` | aitranss 依赖的 MKL 库路径 | 空 |
| `te_mem` / `te_walltime` / `te_gres` | aitranss 资源 | `8G` / `02:00:00` / 空 |

输入渲染器在缺少程序安装路径时会把 `UNCONFIGURED` 写进作业脚本（如
`export g16root=UNCONFIGURED`），这样的脚本到集群会直接失败——0.1.1 起提交前会再扫一遍，
仍含 `UNCONFIGURED` 时 `--submit` / `smj run` 直接拒绝（`StageError`，退出 1）。`smj preflight`
在**非 `dry-run`** 模式下检查 Gaussian 许可、FHI-aims 与 aitranss 可执行文件，缺一项即 error
（退出码 1）；`molecule.opt_engine: aims` 时跳过 Gaussian 检查（记 info
`gaussian_not_required`）。`smj run` **不会**自动替你跑 preflight；`dry-run` 不触网、也不核对
二进制，干跑通过不等于集群能跑。

### 6.1 GRES 与节点独占（全项目通用）

**纯 CPU 作业也必须显式写 `--gres=gpu:0`。** 这不是偏好，是 Slurm 的行为：节点声明了 GRES
而分区没设默认值时，Slurm 默认**把节点全部 GRES 给该作业**——8 核的作业占住 4 张卡，同节点
第二个作业一律 `PENDING(Resources)`（即使 `CPUAlloc=8/CPUTot=64`、内存空着）。判断方法：
`sbatch --test-only` 给出的预计开始时间正好等于正在跑那个作业的时限终点。`--gres=none`
**无效**；`--gres=gpu:0` 才是「不要卡」。实测（2026-11-24，gpu1，64 核 / 4×RTX 4090）：不写
GRES 时 12 h 的作业把后续 24 个数组任务全堵到时限之后；加 `--gres=gpu:0` 后 8 个数组任务 +
2 个弛豫作业同时跑满 64 核。

规则实现在 `src/smj/slurm.py`（叶子模块，全项目共用）：

| 配置 | 渲染结果 |
|---|---|
| 不写（`gres` / `g16_gres` / `te_gres` / `aims_gres_sched` 留空） | `#SBATCH --gres=gpu:0` |
| 写 `gpu:1` | `#SBATCH --gres=gpu:1` |
| 写 `off` / `none` / `-` / `no` | **整行不渲染**（给没有 GRES 的集群用） |

`aims_gpus` 是另一回事：它是**真正的 GPU 计算模式**（1 GPU ↔ 1 rank，走
`#SBATCH --gpus=N`），与调度用的 `aims_gres_sched` 互不影响；热导链的 FHI-aims 是纯 CPU
（`mpirun -np N`），只用后者。

## 7. 运行模式与离线演练

| 模式 | 行为 | 适用 |
|---|---|---|
| `dry-run` | 只 `prepare`，产出输入/脚本；不建传输层、不提交 | 本机装配输入、CI、评审 |
| `local` | 在本机 `bash <script>` 同步执行，哨兵 `.dsh_done` 记退出码 | 有 Gaussian/FHI-aims 的工作站、调试 |
| `slurm-ssh` | 上传 → `sbatch` → 轮询 → 回取 | 真实集群 |

`local` 需要 `bash`（Windows 上装 Git-Bash/WSL 并加入 PATH）；没有 bash 时
`LocalTransport` 会明确报错并建议改用 `dry-run`。

不想连集群也想演练远端链路时，用 `smj.testing.FakeTransport`（内存实现
`run/put/get/mkdirs`，记录每条命令；`simulate_done(remote_dir, rc)` 可造哨兵）：

```python
from smj.config import load_config
from smj.runner import StageRunner
from smj.testing import FakeTransport
from smj.transport import CommandResult

transport = FakeTransport()

def on_run(command, cwd, timeout):
    if "sbatch" in command:
        return CommandResult(0, "Submitted batch job 4242")
    return None

config = load_config("smj.yaml")
config.run.mode = "slurm-ssh"        # 演练远端链路需 slurm-ssh（local 不演练上传/sbatch）
config.cluster.host = "fake-cluster"
config.cluster.remote_root = "~/smj-runs"
config.cluster.partition = "main"
runner = StageRunner(config, transport=transport, dry_run=False)
runner.prepare("molecule_opt")
sub = runner.submit("molecule_opt")  # 只走内存：清理 → 上传 → 记录 job_id=4242
print(sub["job_id"], sub["cleaned"], len(sub["uploaded"]))
```

`--wait` 的轮询探针是一条 shell 命令，FakeTransport 需要按 `@@SENT/@@QRC/@@ID` 协议模拟
输出（可参考 `tests/test_state_machine.py` 的 `_SbatchTransport`）；只验证提交/清理逻辑时
到 `submit` 为止即可。FakeTransport 不模拟排队与真实程序行为。

## 8. run 目录布局

```text
<run.dir>/<run.name>/            # run.dir 是 run 根，默认 "." → ./<name>/
├── state.json                   # 阶段状态机（status/job_id/时间戳/资源/哈希/results）
├── run_spec.json                # 运行参数快照（完整解析配置、协议指纹、软件版本）
├── run_spec.previous.json       # 仅 --force 重绑时保留的上一份快照
├── manifest.json                # 产物清单（sha256、大小、阶段、回取模式）
├── report.md                    # 人读报告：概览/阶段状态/输入摘要/资源/输运/失败/产物
├── saved_structures/            # 结构归档（已 gitignore）
│   ├── 0001_molecule_opt_input.xyz
│   ├── 0002_molecule_opt_optimized.xyz
│   ├── 0003_aims_tip_relax_molecule_tips.in
│   ├── 0004_electrode_build_junction.in
│   └── ...
├── molecule_opt/                # 每阶段一个目录，输入+产物都在里面
├── aims_tip_relax/
├── electrode_build/
├── aims_scf/
├── aitranss_te/
└── junction_analyze/            # results.json  T_E.png  T_E.pdf
```

`state.json` 是唯一状态来源：`smj status` 读它；`smj report` 由它 + 产物目录生成
`manifest.json` / `report.md`（默认不覆盖已存在的报告，`--force` 才重写）。

`saved_structures/manifest.json` 把每份结构与产出它的计算绑在一起（`stage`/`kind`/`format`/
`engine`/`sha256`/`natoms`/`source`/`created_at`），带结果的条目还记结果快照。归档点覆盖
`molecule_opt`（input / optimized）、`aims_tip_relax`（molecule_tips）、`electrode_build`
（junction）与 `au_relax`（junction_relaxed）。结构文件与源文件逐字节一致，可直接用
`sha256` 对账；归档目录已 gitignore，重复 prepare/collect 追加新条目而不覆盖历史；归档失败
只记阶段 note，不阻断计算。

## 9. 附带功能

| 命令 | 作用 | 产物/输出 |
|---|---|---|
| `smj preflight` | 提交前检查：分子可读/原子重叠、species 覆盖、建结几何闸门、资源上限；非 `dry-run` 时再加集群/SSH 连通、远端目录可写、二进制/许可 | 结构化 issues；有 error 退出 1 |
| `smj status` | 读 `state.json`，打印阶段/状态/job id/远端目录/耗时/备注 | 终端表格（`--json` 机器可读） |
| `smj report` | 由 run 目录生成 `manifest.json` + `report.md`（9 节：概览/判定/结构复核/阶段状态/输入摘要/资源/输运/失败原因/产物清单）；缺 `TE.dat` 时物理判定为「无法判定」而非通过 | 报告文件；默认跳过已存在文件，`--force` 重写，`--no-checks` 不算判定，`--strict` 在判定失败/阻断时退出 1 |
| `smj siesta-kconv` | 比较两个已采集 SIESTA run 在 E_F 处的 $G/G_0$，判断横向 $k$ 点相对变化是否在容差内 | markdown 表或 `--json`；`--json-out kconv.json` 供 report/review 升级物理判定 |
| `smj analyze` | 对 `aitranss_te/TE.dat` 做 Landauer 分析（`log10_G_over_G0_like`、`S_uV_per_K`、`k_e_pW_per_K`、`ZT_electronic`），写 `analysis.json`；`--plot` 按统一版式出图 | `analysis.json`（含 `independent` 复核结果） |
| `smj plot` | 按**统一版式**画 T(E)（四边框/刻度朝内/E_F 虚线/log 纵轴/固定配色，见 `docs/plot_style.md`）；可叠加多条，`--layout panels` 每 run 一个 panel | `T_E.png` + `T_E.pdf`（600 dpi） |
| `smj pdos` | 分组 PDOS：读 `mos.aims`（开壳层 α/β 通道）与 `basis-indices.out`，按 `--groups molecule=1-20,left=21-52` 投影；权重按每态 Σc² 归一；`--plot` 出上下两栏共享 x 轴的图 | 终端摘要或 `-o` 写 `smj.pdos.v1` JSON；缺完整本征向量时显式失败（`--fetch` 按清单整取） |
| `smj review` | 结构复核门：建结几何 + 连接核对（指纹/表面索引偏差）。默认由管线在 `electrode_build` 后自动登记（`who=auto`，审计不过则拒绝登记并阻断）；也可人工签 `--approve --who <名字>` | `review.json`、`connection_check.json`；`blocked` 退出 1 |
| `smj spin` | 开壳层自旋汇总（只读）：双通道 Tα/Tβ(E_F)、P(E_F)/P(L0)、Gα/Gβ/Gtotal、Sα/Sβ/S_total、P_S；Hirshfeld 分区与分子内 +/− 自旋矩 | 终端摘要或 `--json`；不写文件 |
| `smj audit` | 本地一致性检查（不连远端）：state 与阶段目录/产物/job id 对账 | issues；有 error 退出 1 |
| `smj verify` | 安装自检：Python/PyYAML/numpy、junction 内核、模板、阶段模块 | issues；有 error 退出 1 |
| `smj plan` | 打印六阶段计划、依赖与当前状态，不落盘、不提交 | 终端表格 |

退出码：`0` 成功/作业已结束；`1` 失败或配置/输入错误；`2` 未完成（`--wait` 超时、作业可能
仍在跑，或 `run` 有阶段停在 `waiting`），以及**连接核对签署被拒绝**（审计不过 / 出图失败 /
缺 metadata）。argparse 用法错误也返回 2。

### 9.1 判定与连接核对

- `smj report` 默认算物理判据并写进 `manifest.verdict`；缺 `TE.dat` 时登记 `te_present`
  （engineering/error）且结论是 `inconclusive`（**证据缺失 ≠ 通过，也不等于否证 H0**）。
- **默认自动**：`review.auto_connection_check: true` 时 `electrode_build` 收集完成即由管线
  自动跑表面审计并登记（`who="auto"`）；审计不通过时**拒绝登记**，`smj review` 仍 `blocked`。
- **闸门**：`review.connection_check: true`（默认）→ 没有有效记录（缺文件或指纹与当前
  `geometry.in` 不一致）时 `smj review` 直接 `blocked`；人工复看后 `smj review --approve
  --who <名字>` 覆盖（图在 `connection_check_viz.png`，审计在 `connection_check_audit.json`）。
  想恢复「必须人工签」：设 `auto_connection_check: false`。
- **临时开关**：`--no-connection-check` / `--connection-check` 只作用于当次调用，不写回
  配置、不进协议哈希。旧名（`require_a2` / `a2_deviation` / `surface_check*` 等）仍被接受，
  加载时提示改名；旧文件名仍可读。
- **复核门**：`run_spec.json` 记录协议指纹；协议漂移默认拒绝，确认重绑才 `--force`（旧快照
  存 `run_spec.previous.json`）。两个例外不改物理参数：只差 `molecule.family` 记
  `provenance_family_relabel`；只差协议 schema 形状记 `provenance_schema_evolved` warning。
  分子几何内容按 `run_spec.json` 的 `molecule.sha256` 比对，坐标一改即 `provenance_drift`。

### 9.2 运行溯源与收敛扫描

- 第一次 `prepare` 在 run 根写 `run_spec.json`：完整解析配置、分子与电极库 sha256、
  `protocol_sha256`（只覆盖会改变物理结果的子集）、SMJ/Python 版本、git commit/dirty、
  软件路径与本地可读二进制的 sha256。
- `state.json` 每阶段记录 `inputs_sha256` / `outputs_sha256` / `parent_stage` /
  `parent_fingerprint`；`aims_scf`、`aitranss_te` 在 `prepare` 时校验上游 `geometry.in` 与
  电极 metadata 的 `surface_fingerprint`，不一致直接 `StageBlocked`。
- `manifest.json` 带 `run_spec` 与 `provenance`；旧 run 无 `run_spec.json` 时可用当前配置
  重建，但标记 `reconstructed: true` 并告警。
- **收敛扫描**（`scripts/scan_convergence.py`）把「改一个参数重跑一遍」变成可复现矩阵，
  默认只写计划：

  ```bash
  python scripts/scan_convergence.py plan smj.yaml \
      --axis electrode.nlayers=3,4,5 --out scan/
  python scripts/scan_convergence.py run scan/scan.json --yes   # 必须 --yes
  python scripts/scan_convergence.py compare scan/scan.json --tolerance 0.05
  ```

  轴键先按 `smj.config` 校验；`compare` 读各变体 `junction_analyze/results.json`，沿轴比较
  相邻两档的 S / log10 G / ZT / k_e，多轴时只配对「其余轴相同」的行；缺结果记 `incomplete`，
  **不把缺结果当 0**。展宽 σ 属分析侧参数，不在扫描矩阵里。

### 9.3 接触构型矩阵（`smj contacts`，SIESTA-only）

```bash
smj contacts plan -c smj.yaml --motif flat,adatom --height 2.35,2.5 -o scan/
python scripts/scan_convergence.py run scan/scan.json --yes
smj contacts compare scan/scan.json --out contacts.md
```

- `--site` 只对 `flat` 有效（top/bridge/fcc/hcp），`trimer`/`pyramid` 位点由几何固定；
  `--side both`（默认）把右电极接触整段镜像自左电极。
- `trimer`/`pyramid` 要求电极 `in_plane` 的 `min(nx,ny) >= 2`，plan 阶段就报错；
  `--max-variants`（默认 32）防止误输入展开成几十条完整链。
- `compare` 同时读 `siesta_junction_relax/geometry.json`（意图）与 `contacts.json` /
  `results.json["contacts"]`（实测）；位点迁移与协议不一致的行显式标注、不参与分组统计。
- 它**不给「最优接触」结论、不改 physics verdict**，只把证据摆齐。

### 9.4 ΔSCF 电离势 / 电子亲和（可选阶段 `molecule_dscf`，SIESTA-only）

默认关闭。打开后电子链在 `molecule_opt` 之后多一个阶段，用同一几何、同一立方超胞、同一基组/
网格/XCF 做中性、阳离子、阴离子三个单点：

```yaml
siesta:
  dscf:
    enabled: true            # 默认 false：链路与 0.3.0 一致
    cation_multiplicity: 2   # 中性 multiplicity == 1 时可省略
    anion_multiplicity: 2
```

- `IP = E(cat) − E(neu)`、`EA = E(neu) − E(an)`、`U = IP − EA`，写进
  `molecule_dscf/dscf.json`（`smj.siesta-dscf.v2`）。
- 中性开壳层必须显式给两个离子多重度，工具不猜初态；电子数与多重度矛盾、非零电荷直接报错。
- 硬验收：三份日志都收敛、总能解析成功、`.XV` 与 `opt.xyz` 几何在晶格最小像下一致、带电态
  日志含立方胞 Madelung 修正标记。
- SIESTA 把带电立方胞的 Makov–Payne 领头项 `Emadel` **加进总能**（5.4.2：`Emad =
  q²·α/(2L)`，立方胞 α=5.6745947），`ip/ea/u` 直接由日志总能相减；`ip_uncorrected/...` 是
  「总能 − Emadel」的诊断口径，来源记在 `states.*.madelung_source`。
- EA 对弥散函数敏感：DZP 类基组常给出 `EA < 0`（阴离子不束缚），会写进 `warnings`。
- 这是**气相垂直**量，不是器件里的充电能；`smj report` 单列一节，**不改变**
  `physics_verdict`。`smj stage molecule_dscf --run` 可单独跑。

## 10. 声子热导

给定 Au–分子–Au 结，算声子热导 `G_ph`（pW/K）与声子透射谱 `T_ph(ħω)`。**它不是 κ**：
单分子结没有确定截面积，块体的傅里叶定律 / Wiedemann–Franz / 动力学理论都不适用，能报的
只有热导 `G`（W/K）本身。

**前置条件比电子链少**：只需要 FHI-aims（任何带 `compute_forces` 的版本，有限位移不依赖
DFPT），电极力常数随包发布，不用自己先算体相：

```bash
smj lead-fc --show          # 资产身份：Au / 4.078230 Å / 3×3 / 2 层 / sha256
smj lead-fc --export my_lead   # 导出后可用 thermal.lead_fc 指向自己的版本
```

`smj.yaml` 里打开（其余键都有可用默认值）：

```yaml
thermal:
  enabled: true
  electrode: {in_plane: [3, 3], layers: 4, device_layers: 2, vacuum: 20.0}
  fc:        {displacement: 0.01, cutoff: 10.0, array_parallel: 8, k_grid: [1, 1, 1]}
  negf:      {eta_meV: 0.05, energy_step_meV: 0.05, band_top_meV: 19.5}
```

热导链**独立于电子六阶段链**（D12）：不出现在 `smj status`/`plan` 默认输出里，也不接受
`run --from/--to` 区间，逐阶段用 `smj thermal --stage X --run`。

| 阶段 | 做什么 | 产物 | 上机 |
|---|---|---|---|
| `thermal_device` | 建 Au(111) 3×3 周期板 + 去质子化分子，标 `layer_index`/`side`/`role`；`S–Au = gap/2 + au_s_distance − S–S/2` | `geometry.in`、`device_metadata.json` | 本地 |
| `thermal_relax` | 弛豫（冻结最外层 `freeze_outer_layers` 层），模板带 `compute_forces .true.`、`preconditioner kerker 1.5`、`k_grid K K 1` | `geometry.in.next_step`、`aims.out` | 1 个作业 |
| `thermal_fc` | 对器件区每个自由度做 ±0.01 Å 中心差分（6N 个点）→ 读力 → 力常数 | `force_constants.npy`、`displacements.json`、`forces_all.json` | 数组作业 |
| `thermal_analyze` | 拼 lead 力常数 → 动力学矩阵 → ASR 诊断 → 表面自能 → `T_ph` → Landauer 积分 | `thermal.json`、`thermal_spectrum.*`、`thermal_conductance_vs_temperature.*` | 本地 |

nap-sh 实测（2026-11）：90 原子（Au 72 + 分子 18）、器件区 54、**324 个位移**、8 路并发
**约 9 h**（单点 20–35 min）；`G_ph(300 K) = 13.72 pW/K`、`G_Q = 283.93 pW/K`、
`N_eff = 0.048`，300 K 已达高温平台的 98.9%。

判定走 `smj review` 的 `thermal` 块，十条判据：`ph_transmission_present`、
`ph_relax_converged`、`ph_band_top_zero`、`ph_quantum_bound`、`ph_acoustic_limit`、
`ph_asr_residual`、`ph_fc_symmetry`、`ph_imaginary_modes`、`ph_lead_cell_match`、
`ph_grid_independence`。error 门未过 → 顶层 `blocked`；warn 门未过或**缺证据** →
`thermal.verdict = inconclusive`（不会判 pass）。

两条容易踩的硬约束：

1. **热导器件与电子链器件不是同一体系**。热导用 Au(111) 周期板（有主层才能做半无限表面
   自能），电子链用金字塔团簇；`G_ph` 与 `G/G0` **不可并列**，`smj report` 的
   `## 5. 热导（声子）` 有强制提示。
2. **η 是数值正则化参数，不是物理线宽**。换 η 等于换方法：本体系 η 由 0.5 降到 0.05 meV，
   `G_ph` 由 10.9 升到 13.7（+25%）。协议值冻结在 0.05 meV / 0.05 meV 步长（D15），与文献
   横比必须同 η，或显式声明为「η→0 外推值」（外推约 13.8 pW/K）。

### 10.1 扫参、跨 run 比较与审计

- **扫参**：`smj thermal --sensitivity -c smj.yaml` 复用已有 `force_constants.npy` 扫描
  η×步长，写 `sensitivity.json`，并给 η→0 外推（只用生产步长下最小的两个 η 做渐近线性
  外推——`G(η)` 是饱和的，全局拟合会被低端陡坡拖出比最小 η 还小的值）。生产配置
  η=0.05/步长 0.05 时 G_ph≈13.72，步长引起的相对变化最大 2.46%（梯形积分底噪）。
- **跨 run 比较**：`smj thermal-compare runs/` 先比协议再比数（温度、η、实际能量步长、
  `band_top_meV`、`lead_fc_sha256`、右电极坐标变换），任一不一致在表前点名；`--strict`
  遇到协议不一致直接返回非零。跨协议的 `G_ph` 互比等于换方法（D15）。
- **数组作业掉点**：`smj thermal --stage thermal_fc --retry missing`（或 `--retry 17,203`）
  复用已 prepare 脚本、只换 `--array=` 槽位；`fc_summary.json` 里若 SCF 未收敛会直接报错。
- **环境与收敛**：`thermal_analyze` 另写 `environment.json`（版本、numpy、aims 二进制
  sha256、species 摘要、lead FC sha256；`identity()` 不含路径）与 `thermal.json.convergence`
  （力常数截断/铅层数/器件区三条轴）。`thermal-compare` 单列「环境不一致」与「协议不一致」。
- **历史审计**（`cb65abf` 版本，仅描述该旧版本）：截断 4/5/6/7/8/10/12 Å → 14.36/15.29/
  15.48/15.48/15.93/15.93/15.93 pW/K（散布 9.8%）；6 层周期胞是 A–B–C–A–B–C 堆垛，参考层
  1 不能由层 0 平移拼出（「两层主层 11.12 / 三层 11.38」已撤回）。旧非对称矩阵交换左右电极
  后 300 K 热导 15.107394 → 16.106344；改用互易矩阵与相邻主层后两种方向均为
  **15.194481 pW/K**（ASR 残差：完整器件行 2.15×10⁻¹³，实际输运分区 0.182 eV/Å²，相对
  0.00277，门限 0.001）。另有 2 个虚频模低于 −10 cm⁻¹，本例复核为 `inconclusive`。
  A/B 两套位移结果可用 `python scripts/gen_au_lead_fc.py --assemble runs/lead-fc
  runs/lead-fc-layer1 --out lead-ab` 生成独立资产；原始审计见
  [lead-mapping-audit](docs/lead-mapping-audit-2026-11-25.md)。

## 11. 与上游 AgenticDFT 的关系

- **本仓自维护内核**：`src/smj/junction/`（含模板）自 0.2.2 起由本仓直接维护，源自
  `agenticdft/agenticdft/tools/junction/`，来源与本地变更史记在
  `src/smj/junction/PROVENANCE.json`，**不再与上游逐字节同步**：`scripts/sync_core.py`
  已退役，不要再用它覆盖内核文件。
- **唯一的一致性契约是结果**：`demo/demo-reference.json` 记录 4 份示例谱的 G/G0、S、κe、
  ZT 与峰位；`gen_demo_reference.py --check` 与 `tests/test_demo_regression.py` 守住数值。
  与主仓对同一 TE.dat 的结果分叉时用 `python scripts/crosscheck_agenticdft.py <TE.dat>`
  对账（可选、不进 CI）。
- **台账**：`PROVENANCE.json` 的 `files` 是内核文件 sha256（改过内核必须重跑
  `python scripts/gen_junction_provenance.py`，否则 `smj verify`/CI 报哈希过期）；
  `local_patches` 记录历史本地变更（id / commit / files / what / why / tests）；`repo_commit`
  是生成时所在提交，**不参与**校验。
- 主仓的 VASP 运行根（`agenticdft/work/`）与本包无关；本包 run 产物落在
  `run.dir/run.name/`（默认 `./<name>/`），不写主仓 `results.db`。

## 12. 已知限制

- **不自带 DFT 软件**：Gaussian 16、FHI-aims、aitranss 的二进制、许可证与 species 基组都
  不随包分发，需要集群/工作站已有并按 §6 配好路径；没有它们时只能 `dry-run` 或跑两个本地阶段。
- **Windows 本机执行需要 bash**：`run.mode: local` 依赖 `bash`；`slurm-ssh` 还需要可用的
  `ssh`/`scp` 与目标集群免密登录。沙箱内网络受限时，请在宿主 shell 里执行真跑。
- **结构确认默认自动、可退回人工**：`electrode_build` 之后的连接核对默认由管线自动登记
  （`who=auto`），审计不通过时拒绝登记、`smj review` 仍 `blocked`；想强制人工看图再签，设
  `auto_connection_check: false`，再用 `smj review --approve --who <名字>` 签。签名绑定当前
  `geometry.in` 的 sha256（几何一改、哪怕只平移 0.05 Å，旧签名即失效），只有显式
  `review.accept_deviation` 才降为 warning 并标注「人工豁免」。
- **口径不可混**：Au60 与 20 Au/侧的绝对值不可直接比较；电子 `ZT_e` 不是总 ZT。热导链的
  `G_ph` 是**另一个器件**（周期板，见 §10），`thermal.json` 的 `zt.available` 恒为 `false`
  并写明原因——不要拿两个器件的分子结论互相拼成总 ZT。
- **电极厚度/元素**：`au_per_electrode` 只在 `source: builtin` 生效（`null`=完整 60 Au/侧；
  整数按完整原子层截断，30→35/侧；上限 30），`library` 时被完全忽略；`electrode.element`
  改的是电极金属本身（tip 同元素），已登记晶格常数可直接换、其它须显式 `a_lattice`，下游
  一律从 `electrode_metadata.json` 取元素（缺键按 Au）。细节见 §5.1。
- **锚定化学不可混**：`2.40–2.44 Å` 是去质子**硫醇盐**的 Au–S **判据带**（Jackson 2009
  一手锚点 S–Au = 2.42 ± 0.02 Å），且只按 Au 标定；`2.40–2.49 Å` 只是 `contacts.py` 的
  **建结目标/搜索带**（初猜排序用），不是判据带，两者不要混用；非 Au 电极只报告接触距离、
  不做该带有源判定。`-SCH3` 等**硫醚**的 S–Au 是配位接触（2.6–2.7 Å 也可能正常），`smj
  review` 按 S 的成键环境分流，不把该带套到硫醚上。分子里没有 S 也能建结：
  `left_anchor`/`right_anchor` 写 N/Se 等任意元素或 1-based 序号；`strip_thiol_h: null`
  只对 S 锚自动去质子，其它锚保留 H。非 S 锚只报告锚–金属接触距离，不套任何键长带。
  默认 `anchor_au_s_target: null`、`pin_contact: false`：只用 `au_tip_distance` 放初始
  几何，最终键长/角度由 `aims_tip_relax` 全原子弛豫决定；不要把 2.40 Å 当作目标键长。
- **开壳层结（自由基）已接线，但口径有限**：`multiplicity > 1` 会一路带到
  `aims_tip_relax`/`aims_scf`（`spin collinear` + `fixed_spin_moment = M−1` + 逐原子
  `initial_moment`；不指定时退回 `default_initial_moment 0.1`；`fixed_spin_moment: false`
  释放约束做对照；非零 `charge` 均分成 per-atom `initial_charge`）。SCF 产
  `alpha.aims`/`beta.aims`，`aitranss_te` 用 `$uhfmo_alpha`/`$uhfmo_beta` 读双通道；
  `junction_analyze` 在 `results.json` 给 `spin` 块。**但**总 G/S/k_e/ZT 仍按
  `(Tα+Tβ)/2` 双通道均值口径，且未考虑自旋轨道耦合、非共线磁构型、SOMO 与电极的强关联
  近藤效应——不要把平均透射当自旋分辨结论。`molecule.charge` 是整个模型的电荷；
  `fixed_spin_moment` 固定的是整个结。展示层：`smj report` 在有 `spin` 时输出 §4.1 自旋
  通道小节；`smj review` 对 `multiplicity>1` 记 `open_shell_uncalibrated` 并给 `spin` 块；
  `smj spin` 只读汇总上述量。逐条对照与缺口清单见
  [自由基单分子结：实现对照与开发规划](docs/自由基单分子结-实现对照与开发规划.md)。
- **自旋证据**（默认关闭）：`transport.extra_outputs: [hirshfeld, spin_density]` 让
  `aims_scf` 写出 Hirshfeld 与自旋密度 cube，collect 核验产出；`aims.out` 的逐原子
  Hirshfeld 自旋矩解析到 `spin_partition.json`，`smj report` §4.1 给「分子 / 接触区 / 电极」
  份额——总磁矩守恒不能说明自由基还在分子上（`runs/ttf-cation` 总矩 1.0000 μB 里分子只占
  0.0056，`smj review` 记 `spin_localized_off_molecule`）。破缺对称单重态用
  `multiplicity: 1` + `broken_symmetry: true` + 反号初矩；FHI-aims 单行列式 BS 近似不给
  ⟨S²⟩，第一手证据是 Hirshfeld 局部自旋矩。该关键字组合在 FHI-aims 221103 上尚未实测，
  首次使用请在小系统确认。
- **超时不是失败**：`--wait` 超时后状态留在 `waiting`，作业可能仍在跑；稍后重跑
  `smj stage <stage> --wait` 即可。
- **资源估算是申请下限**：132 原子锚点外推，体系明显偏离时应按实测回填，不要当保证值。

## 13. 故障排查

| 现象 | 先看 |
|---|---|
| `smj init` 说配置已存在 | 加 `--force`，或换目录 |
| 阶段卡在 `pending` | 先 `--prepare`；`smj status` 看 note |
| `--submit` 报「尚未 prepare」 | 先 `smj stage <stage> --prepare` |
| 远端提交失败 | `smj preflight`；看 `cluster.env` 的 `g16root`/`aims_bin`/`aitranss_bin` |
| 轮询一直 `waiting` | 正常排队或超时；`smj stage <stage> --wait` 可重复执行 |
| `failed` 且 exit_code 非 0 | 看 `<stage>/slurm-*.out`、`aims.out`/`mol.log` 尾部 |
| 报告没更新 | `smj report --force`（默认跳过已存在文件） |
| 独立复核与管线不一致 | `smj analyze` 的 `independent_check` 结果，先查单位/口径 |

## 14. 许可证

MIT License，见 [LICENSE](LICENSE)。Copyright (c) 2026 AgenticDFT contributors。
