# SMJ 计算流程梳理（smj-toolkit 0.4.2）

> 依据 0.4.x 工作树逐文件核对（2026-12-08）：`src/smj/` 下的 `state.py`、`runner.py`、`config.py`、`resources.py`、`preflight.py`、`review.py`、`a2.py`、`report.py`、`verdict.py`、`provenance.py`、`analysis.py`，`stages/*`（electronic 六阶段 + thermal 四阶段）、`siesta/*`（stages.py / spectrum.py / dscf.py / report.py / kconv.py / contacts.py）、`junction/*`（inputs / tcontrol / self_energy / landauer / criteria / validate / electrode / electrode_library）。
>
> 与 0.2.x 版（2026-11-15）相比，本版**新增**：SIESTA/TranSIESTA 六阶段链 + 可选 ΔSCF、声子热导四阶段链、判据注册表扩到 24 条（电子 14 + 声子 10）、双轨判定（`passed` 工程 / `physics_verdict` 科学）、报告 10 节、状态机补齐 `submit_unknown` 与 collect 失败语义。
>
> 默认值口径：表中「默认」= **smj.yaml 不写该键时生效的值**（数据类默认）。`smj init` 生成的模板可能只列出一部分键（`siesta` / `thermal` 两段**不在模板里**，需要手写，见 §2.B0 / §2.C0）。单位与量纲单独注明。
>
> 机器可生成的参考表——CLI 子命令与参数、**全部**配置默认值、每阶段依赖/脚本/产物、24 条判据与来源、阶段序与退出码——见 [`reference.md`](reference.md)：由 `python scripts/gen_docs.py` 从代码生成，CI 用 `gen_docs.py --check` 校验。本文只写流程与口径，不复抄那些表；两者冲突时以 `reference.md`（即代码）为准。

---

## 0. 一句话架构

SMJ 是在一套执行框架上跑的**三条计算链**：电子输运 FHI-aims+AITRANSS（A 链）、电子输运 SIESTA/TranSIESTA（B 链）、声子热导 FHI-aims 有限位移 + NEGF（C 链）。每条链阶段顺序固定、阶段之间只通过 `<run>/<stage>/` 下的**文件**耦合、状态统一记在 `<run>/state.json`；每个阶段都是 `prepare → submit → wait → collect` 四动作（本地阶段只有 `prepare → collect`），上游产物缺失或上游未收敛时**拒绝猜测**（fail-closed）。

```
                      molecule.xyz
                          │
        ┌─────────────────┼──────────────────────┐
        │ A 链（aitranss）│ B 链（transiesta）    │ C 链（thermal）
        ▼                 ▼                      ▼
 ① molecule_opt     ① molecule_opt        ① thermal_device
        │                 │                      │
 ② aims_tip_relax   ② molecule_dscf*      ② thermal_relax
        │                 │                      │
 ③ electrode_build  ③ siesta_electrode    ③ thermal_fc（Slurm 数组）
        │                 │                      │
 ④ review ────────── ④ siesta_junction_relax   ④ thermal_analyze
        │                 │                      ▼
 ⑤ aims_scf         ⑤ transiesta_scf       thermal.json（G_ph、ZT_total）
        │                 │
 ⑥ aitranss_te      ⑥ tbtrans_te
        │                 │
 ⑦ junction_analyze ⑦ junction_analyze
        │                 │
 ⑧ smj report       ⑧ smj report
        ▼                 ▼
  报告 + 双轨判定    报告 + 双轨判定
```

- **A 链远端阶段**（`needs_submit=True`）：`molecule_opt`、`aims_tip_relax`、`aims_scf`、`aitranss_te`；**本地阶段**：`electrode_build`、`junction_analyze`。
- **B 链远端阶段**：`molecule_opt`、`molecule_dscf`、`siesta_electrode`、`siesta_junction_relax`、`transiesta_scf`、`tbtrans_te`；**本地阶段**：`junction_analyze`。
- **C 链远端阶段**：`thermal_relax`、`thermal_fc`；**本地阶段**：`thermal_device`、`thermal_analyze`。
- A/B 两条链共用阶段名 `molecule_opt` 与 `junction_analyze`，但**实现不同**（`stages/junction_analyze.py` vs `siesta/spectrum.JunctionAnalyzeStage`），由 `transport.backend` 决定装载哪一套。
- 旧阶段 `au_relax`（及旧名 `gaussian_opt` / `au60_build`）已移出主链：`au_relax` 仅供历史 run 或显式 `smj stage au_relax`；旧名走别名回退读取。

---

## 1. 步骤总览（先看这四张表）

### 1.1 A 链：FHI-aims + AITRANSS

| # | 阶段 | 命令 | 软件 | 目的 | 关键默认 | 产物 |
|---|------|------|------|------|----------|------|
| 0 | 初始化 | `smj init` | — | 生成 smj.yaml | `mode=dry-run`（模板） | `smj.yaml` |
| 1 | 预检 | `smj preflight` | — | 结构/物种/资源/集群/二进制 | 不触网 | 终端 / `--json` |
| 2 | 分子优化 | `smj stage molecule_opt` | FHI-aims（或 G16） | 单分子平衡几何 | PBE/light，力 `1.e-2` eV/Å | `opt.xyz` |
| 3 | 加 tip 弛豫 | `smj stage aims_tip_relax` | FHI-aims | 锚–金属接触几何 | `au_tip_distance 2.35 Å`、`pin_contact false`、`tip_direction open_face` | `geometry.in.next_step` |
| 4 | 建电极 | `smj stage electrode_build` | 纯 Python（本地） | tip → fcc(111) 团簇，冻结结几何 | `source library`（37 原子）/ `builtin`（35 或 60/侧） | `geometry.in` + `electrode_metadata.json` |
| 4.5 | 结构复核 | `smj review` | — | 结构闸门 + 连接核对 + 溯源；可选 `review.require_two_sides` 要求电极分居两侧 | `connection_check true`、偏差 `0.15`、自动登记、`require_two_sides false` | `review.json` |
| 5 | 静态 SCF | `smj stage aims_scf` | FHI-aims | 冻结几何单点波函数 | `KS_method serial`，SCF 500 步 | 4 件：`aims.out`/`omat.aims`/`mos.aims`/`basis-indices.out` |
| 6 | 透射谱 | `smj stage aitranss_te` | Aitranss | NEGF 自能 + T(E) | 窗口 E_F±2 eV/801 点；σ 0.05/0.10 Ha | `TE.dat`（+`te.out`） |
| 7 | Landauer | `smj stage junction_analyze` | 纯 Python（本地） | G/G0、S、k_e、ZT_e | `temperature 300 K` | `results.json`（+`T_E.png/pdf`） |
| 8 | 报告判定 | `smj report` | — | 汇总 + 双轨判定 | 缺 TE.dat → inconclusive | `manifest.json`、`report.md` |

### 1.2 B 链：SIESTA / TranSIESTA

| # | 阶段 | 目的 | 关键默认 | 产物 |
|---|------|------|----------|------|
| 0 | 手写 `smj.yaml` | `transport.backend: transiesta` + `siesta:` 段 | 模板不含此段 | — |
| 1 | `molecule_opt` | 立方超胞 + Γ 点弛豫 | `molecule_vacuum_ang 10`、力 `0.02` eV/Å | `opt.xyz`、`molecule.json` |
| 2 | `molecule_dscf`（可选） | 中性/阳/阴三个单点 | `siesta.dscf.enabled` | `dscf.json`（schema `smj.siesta-dscf.v2`） |
| 3 | `siesta_electrode` | 周期性 Au(111) 主层 | `electrode_kgrid [1,1,12]`、`mesh_cutoff 300 Ry` | `electrode.HSX`、`electrode.TSDE`、`electrode.json` |
| 4 | `siesta_junction_relax` | 接分子、去 S–H、固定锚定原子 | 力 `0.02` eV/Å | `final_geometry.json`、`contacts.json`、`relax.json` |
| 5 | `transiesta_scf` | 开边界自洽（零偏压） | `device_kgrid [1,1,1]`、`smearing 0.025 eV` | `device.TS.HSX`、`device.TSDE`、`scf.json` |
| 6 | `tbtrans_te` | 透射谱（NetCDF） | 与 `transport.energy_window` 同网格 | `transmission.tsv`、`spectrum.json` |
| 7 | `junction_analyze` | Landauer + 出图 | 同上 | `results.json`、`T_E.png` |
| 8 | `smj review` / `smj report` | 数值判定（screening + kconv） | 见 §2.B8 | `review.json`、`manifest.json`、`report.md` |

### 1.3 C 链：声子热导（`smj thermal`）

| # | 阶段 | 目的 | 关键默认 | 产物 |
|---|------|------|----------|------|
| 0 | 手写 `smj.yaml` | `thermal.enabled: true` + `thermal:` 段 | 模板不含此段 | — |
| 1 | `thermal_device` | 分子贴两片 Au(111) 周期板 | `layers 4`、`device_layers 2`、`gap 8.4 Å` | `geometry.in`、`device_metadata.json` |
| 2 | `thermal_relax` | 周期板 BFGS 弛豫 | 力 `1.e-2`、k 网格 `(3,3,1)` | `aims.out`、`geometry.in.next_step` |
| 3 | `thermal_fc` | 6·N_dev 中心差分离散（数组作业） | `displacement 0.01 Å`、`array_parallel 8` | `displacements.json`、`force_constants.npy`、`fc_summary.json` |
| 4 | `thermal_analyze` | 动力学矩阵 → T_ph → G_ph | `eta 0.05 meV`、`band_top 19.5 meV` | `thermal.json`、`environment.json`（+2 张图） |

### 1.4 横切步骤（不属于任何一条链的阶段，但决定结果可信度）

| 命令 | 作用 | 何时用 |
|------|------|--------|
| `smj plan` | 打印阶段表 + `next`（不写盘） | 每次改配置后 |
| `smj ensemble` | 构象分支（ETKDGv3 → MMFF94s → RMSD 去重） | 柔性分子 |
| `smj variants` | 化学态对照臂（thiolate / aucap） | 锚定化学不确定 |
| `smj species` | species 目录审计（真实基组档位 + sha256） | 每次换基组目录 |
| `smj siesta-kconv` | 比较两个 run 的横向 k 点收敛 | B 链出物理判定前 |
| `smj contacts plan/compare` | 接触矩阵规划 / 已跑 run 对照 | 接触位点不确定 |
| `smj analyze` / `plot` / `pdos` / `spin` | 独立复核、统一版式出图、PDOS、自旋汇总 | 结果解读 |
| `smj budget` | 不确定度预算：A 类可 RSS、B 类只给单边带 | 报告写误差区间前 |
| `smj benchmark` | 文献锚点双列：同锚定化学的计算值与实验值并排（比值用 ×） | 回答"准不准"时 |
| `smj audit` / `verify` | 本地一致性检查 / 安装自检 | 排障 |
| `smj lead-fc` / `thermal-compare` | 电极力常数资产 / 多 run 热导对照 | C 链 |

全链一条命令：`smj run --from molecule_opt --to junction_analyze`（A 链）。
B 链同一命令，阶段序自动切到 SIESTA 六阶段；C 链用 `smj thermal --run`。
⚠️ **`smj run` 不会自动跑 preflight / review / report**，这三个要单独调用。

---

## 2. 逐步详述

> 本节先讲三条链共用的前置步骤（`init` / `plan` / `preflight`），随后分链展开：A 链见 §2.A、B 链见 §2.B、C 链见 §2.C，横切命令见 §2.5–§2.7。

### 步骤 0：`smj init` —— 生成配置

- **命令**：`smj init [PATH] [--name NAME] [--xyz PATH] [--mode dry-run|local|slurm-ssh] [--force]`
- **目的**：把一份「默认就是模板」的 `smj.yaml` 写到目标目录，用户只改物理参数。
- **默认**：`path="."`；`--xyz molecule.xyz`；`--mode dry-run`（注意：`RunConfig` 数据类里 `run.mode` 默认是 `"slurm-ssh"`，但模板写 `dry-run`）；`--name` 缺省取目录名的小写 slug；同名文件存在时拒绝，`--force` 覆盖。
- **模板覆盖的段**：`run` / `molecule` / `electrode` / `transport` / `cluster` / `paths` / `review`。
- **模板不含的段**（0.4.0 新增能力，需手写）：
  - `transport.backend: transiesta` + `siesta:` 段（B 链）；
  - `thermal:` 段（C 链，需 `thermal.enabled: true`）。
  
  `siesta` 段校验严格：**未知字段直接 `ConfigError`**；写了 `siesta` 却不开 `backend: transiesta` 也报错；B 链不接受 `transport.ener/estep/eend`（必须用相对化学势的 `energy_window`）且 `energy_window_unit` 必须是 `eV`。
- **写出的关键默认**：`run.dir "."`、`clean false`、`keep_going false`；`molecule.opt_engine aims`、`opt_functional pbe`、`opt_basis light`、`opt_force_threshold 1.e-2`；`electrode.source library`、`element Au`、`a_lattice null`、`au_tip_distance 2.35`、`pin_contact false`、`tip_direction open_face`、`strip_thiol_h null`、`vdw true`、`nlayers null`；`transport.temperature 300.0`、`energy_window [-2.0, 0.005, 2.0] eV` 相对 E_F（801 点）；`review.connection_check true`、`connection_check_deviation 0.15`、`auto_connection_check true`。
- **模板里注释掉、要删注释才生效**：`electrode.au_per_electrode`（仅 builtin 生效，library 模式忽略）、`transport.extra_outputs`（开壳层证据 `[hirshfeld, spin_density]`）。**模板里完全没有**：`cluster.time_limit`、`cluster.mem`（见 §3.5），以及整段 `siesta:` / `thermal:`（见 §2.B0 / §2.C0）。`occupation_width` / `charge_mix_param` / `n_max_pulay` / `molecule.family` / `molecule.broken_symmetry` 都在模板里直接给出（非注释）。

> 💡 能量窗口径（2026-11-15 起）：`transport.energy_window` 默认 `(-2.0, 0.005, 2.0)` **eV 且相对费米能级**（`E − E_F ∈ [−2, +2] eV`，801 点）。`aitranss_te` 在 prepare 时从 `aims_scf/aims.out` 读 efermi，平移到 `tcontrol` 需要的 Ha 绝对 `$ener/$estep/$eend`；缺 efermi 直接 `StageBlocked`（不猜）。旧 Ha 绝对三元组仍可读，也可显式写 `energy_window_unit: Hartree`；`transport.ener/estep/eend` 恒为 Ha 绝对值覆盖。

---

### 步骤 1：`smj plan` —— 看阶段表与下一步

- **命令**：`smj plan [-c smj.yaml] [--json]`
- **目的**：不写盘地列出「这台配置会跑哪些阶段、每个阶段什么类型、依赖谁、当前状态、下一步是谁」。
- **行为**：遍历 `state.order`（由 `transport.backend` 与 `optional_stages()` 决定，B 链才会出现 `molecule_dscf`），打印 `# / stage / kind / script / depends / status / input`；`next = state.first_incomplete()`，末行给「下一步: `smj run --from <stage> -c <config>`」或「全部阶段已完成。」
- **注意**：`molecule_opt` 的 `script` 由引擎声明（`engine_for_config(config).script`），不是硬编码。

---

### 步骤 2：`smj preflight` —— 提交前预检

- **命令**：`smj preflight [--stage STAGE] [--no-remote]`
- **目的**：在花钱排队之前，把「结构错、缺物种、资源超限、集群连不上、二进制/许可不在」暴露在本地。`error` 级 issue 阻断提交，`warning/info` 不阻断。
- **默认行为**：`transport=None` 时**完全不触网**；slurm-ssh 模式只记 warning「未执行远端检查」（`require_remote=True` 时升为 error）；`dry-run` 不核对二进制与许可；SSH/远端探测超时 15 s；末尾固定给一条 note「预检不触网、不提交；error 级 issue 阻断提交」。

检查项与阈值（A 链；B 链另有代理分支）：

| 检查 | 级别 | 规则/默认 |
|------|------|-----------|
| 分子结构 | error | 路径未配置/文件不存在/不可解析 → error；可读时记 info（原子数、元素） |
| 分子重叠 | error | 元素对键长下限 = **0.7 × 共价半径和**，3 Å 预筛（`PAIR_CUTOFF`）；>2000 原子跳过 O(N²)，与结构闸门兜底 |
| species 目录 | error | `cluster.species_dir` 或 `paths.species_defaults` 必须存在；逐元素核对 species 文件齐备 |
| 建结几何闸门 | error/warning | 若 `electrode_build/geometry.in` 已存在，跑 `validate_junction_geometry` 全套（见 §6.1） |
| 资源估算 | error | 四个远端阶段逐一估算；超 72 h / 128 GiB 封顶报 `resource_capped`，超预算报 `resource_budget`；本地阶段记「不占预算」 |
| 集群配置 | error | slurm-ssh 必须有 `host` / `partition`，远端工作根默认 `~/smj-runs` |
| SSH 连通 / 远端目录 | error | `ssh true`、`test -d`、`test -w` 三步 |
| 二进制/许可 | error | `aims_bin`、`aitranss_bin`；Gaussian 许可仅在 `opt_engine=gaussian` 时检查（dry-run 全跳过） |
| 运行环境 | info/warn | `build_env`：解释器、包版本、关键环境变量 |

B 链（`transport.backend: transiesta`）走 `_siesta_preflight`：先做同名通用检查，再核对 `siesta` / `tbtrans` 二进制是否可用；**transiesta 二进制必须能报告 NetCDF-4 支持**，否则 `siesta_binary_invalid`（error）——TBtrans 写谱依赖 NetCDF。

---

## 2.A A 链：FHI-aims + AITRANSS 逐步详述

公共前置步骤见 §2.0–§2.2；下面从分子优化开始。

### 2.A0 `molecule_opt` —— 单分子优化

- **命令**：`smj stage molecule_opt --run`（别名 `molecule`、`opt`、`gaussian_opt`）
- **依赖**：无（链首）；**引擎**：`molecule.opt_engine`（`aims` 默认 / `gaussian` 遗留），阶段本体只保留与引擎无关的编排。
- **prepare 做什么**：
  1. 读 `molecule.xyz`（`--xyz` 可覆盖）；`charge`/`multiplicity` 从配置进。
  2. **电子态自洽检查**（`_electron_state` → `smj.checks.total_electrons`）：电子数 = **Σ原子序数 − `charge`**（`ATOMIC_NUMBERS` 只收本仓库用到的元素，缺元素时报「molecule_opt: 无法计算电子数——元素 %s 不在价电子表…」——注意代码把这张表叫「价电子表」，实际存的是原子序数）；`multiplicity < 1` 或电子数 ≤ 0 直接拒绝；再按「电子数奇偶 = 多重度奇偶」校验，矛盾时 `StageError("molecule_opt: 电子数 %d（%s）与 multiplicity=%d 矛盾…")`——写错会被 SCF 当成另一个电子态算出"收敛"结果，下游无法察觉。
  3. 初猜自旋：`molecule.initial_moments`（1-based 原子号 → μB）；开壳层缺省用 `DEFAULT_INITIAL_MOMENT = 0.1 μB`（`spin.py`）与 `fixed_spin_moment`（= M−1，固定 N↑−N↓）。`broken_symmetry: true` 只适用于 `multiplicity=1`，且**要求配置里显式给 `initial_moments`**（合计必须为 0、至少一个非零，否则 `load_config` 直接报错）；净磁矩映射由 `write_initial_moments` 落地。
  4. 引擎写输入后把本次实际用的分子 xyz 归档（`archive_structure(kind="input")`）——之后改 `molecule.xyz` 不影响本 run 的审计链；collect 成功产出 `opt.xyz` 时再归档 `kind="optimized"`（失败分支不留半截结构）。
  5. 引擎写输入：FHI-aims 用 **relax** 模板（见下）；Gaussian 走 `engines/gaussian`。
     ```
     xc                pbe
     occupation_type   gaussian  0.01
     mixer             pulay
     n_max_pulay       10
     charge_mix_param  0.2
     sc_accuracy_rho   1E-5
     sc_accuracy_eev   1E-3
     sc_accuracy_etot  1E-6
     sc_accuracy_forces 5E-3
     sc_iter_limit     1000            # 刻意保持 FHI-aims 自带默认，不沿用 SCF 模板的 500
     relax_geometry    bfgs  1.e-2     # = molecule.opt_force_threshold
     aggregated_energy_tolerance  1.0e-1
     output cube eigenstate HOMO-1，HOMO，LUMO，LUMO+1
     output dipole
     ```
     开了 `extra_outputs: [hirshfeld, spin_density]` 时会写 `Hirshfeld` / `spin_density.cube`；`basis_file` 可覆盖临时基组（Gaussian `gen`），档位仍由 `molecule.opt_basis`（默认 `light`）决定。
  6. 结构**不冻结**：本阶段是唯一会动分子几何的阶段（外加 tip 弛豫那一步）。
- **collect 做什么**：
  1. 三道 fail-closed 闸门（`engines/aims.py:257-301`）：缺 `"Have a nice day"` → `StageError`；出现 `"self-consistency cycle ... not ... converged"`（某一步 SCF 没收敛）→ `StageError`；**没有 `"Present geometry is converged"` 也直接 `StageError`，不降级为 warning**（FHI-aims 到步数上限仍正常退出并写出 `geometry.in.next_step`，非驻点几何会以初猜身份污染 tip 弛豫）。
  2. **几何合理性检查**（`smj.checks.check_geometry`）：最近原子对距离 ≥ 0.7 Å（低于即 `StageError`）；与输入键图对比——重原子断键/解离、元素组成变化 → `StageError`；含 H 键消失只记 note（质子转移可接受）。
  3. **落盘 `opt.xyz`**：坐标**只取 `geometry.in.next_step`**（缺失即 `StageError("molecule_opt(aims) 缺 geometry.in.next_step…")`，**没有回退到 `geometry.in` 的分支**）；原子数、元素组成、原子顺序与 `molecule.xyz` 严格一致。之后后续阶段只认 `opt.xyz`，不再碰 `molecule.xyz`。
  4. **存档**：`saved_structures/NNNN_<stage>_<kind>.xyz`（序号 + 阶段 + kind，清单在 `saved_structures/manifest.json`）——本阶段存 `input`（原始输入）与 `optimized`（优化终点）；SCF 与 TE 这类静态产物不占存档。
  5. 锚定轨道权重（可选）：`frontier_orbitals` + `frontier_orbital_weights`（1.6 Å 球内 |ψ|² 占比）——只作为**证据**记录，不参与判定；读 cube 失败时把原因写进 `frontier_orbital_weights_error`。
  6. Gaussian 分支：`gaussian_opt` 产物归档为 `gaussian/`；有虚频只记 note（没做虚频检查），因 Gaussian 下未跑振动分析（`freq` 默认 true 但只在引擎支持时生效）。
- **默认**：`opt_force_threshold = 1.e-2` eV/Å（最大力分量）、`opt_functional pbe`、`opt_basis light`、`stable_check false`。
- **资源（Gaussian 口径）**：线性估计 `60 s + 10 s/atom`、`4 GiB + 0.05 GiB/atom`、ntasks 1、下限 900 s；aims 口径按 `aims_tip_relax` 行估算（§9）。
- **results 段**（`engines/aims.py:309-358`）：`engine`、`normal_termination`、`atom_count`、`converged`、`force_threshold_ev_per_A`、`max_force_ev_per_A`、`relax_steps`、`geometry_check`、`scf`、`species`（读到 `species.json` 时），另按情况补 `frontier_orbitals`、`frontier_orbital_weights`/`frontier_orbital_weights_error`、`electron_count`；顶层另有 `software`（解析到的 FHI-aims 版本）。**没有** `relax_last_marker`/`relax_log_bytes`（那两个键属于 `aims_tip_relax`）。

### 2.A1 `aims_tip_relax` —— 加 tip 弛豫

- **命令**：`smj stage aims_tip_relax --run`（别名 `tip`、`relax`）
- **目的**：把分子「架」到两枚 Au tip 之间并弛豫接触区，产出后续唯一认的几何。
- **prepare 做什么**：
  1. 读 `molecule_opt/opt.xyz`（`--geometry` 可覆盖）。**不接受 `molecule.xyz`**（`opt.xyz` 缺失即报「需先跑 molecule_opt」）。
  2. **锚定原子解析**：`left_anchor`/`right_anchor` = 元素名（如 `S`）或 1-based 索引。元素名取该元素全部原子；其它元素（N/O/P）报「不支持其它锚定元素」。索引越界报错；两个同名锚点落到同一原子 → `StageError`。
  3. **去质子化**：`strip_thiol_h` 三态：
     - `null`（默认）＝ 仅当锚定为 S 时自动去 S–H，删前要求 S 上恰好 0 或 2 个 H，否则报错；
     - `true`＝ 强制每锚恰好 1 个 H（S–H 或 N–H），多/少于 1 个则 fail-closed，故意不猜（-NH2 可能有两种构型）；
     - `false`＝ 不去（S 以 –SH 吸附）。
     去质子化前把原始几何存成 `opt_neutral.xyz`。多 H 时每个锚按 dihedral 生成多个变体（2026-11-19 起）。
  4. **tip 放置**：逐锚放在锚原子烷基取代基（S–CH3 的甲基碳）反面（`tip_direction: open_face`，缺省；判不出开口面时逐锚回退 axis），或沿几何轴（`axis`，旧默认），或沿孤对电子方向（`lone_pair`：`u = normalize(2·a − n1 − n2)`，要求锚点恰好 2 个 1.95 Å 内邻居），或显式把两枚 tip 分放到分子核心平面两侧（`sandwich`：left 沿 +n、right 沿 −n，用于两侧/垂直结的起始几何）；`au_tip_distance = 2.35 Å`；`pin_contact: false`（接触区自由）；`anchor_au_s_target: null`（不重定位）；`vdw: true`（A a.u.）；`tip_element` 缺省取 `electrode.element`。open_face 下 syn 构象两甲基同侧时两枚 tip 同侧、anti 构象异侧：同侧是构象的物理结果，collect 在 results 里记录 `contact_sides`/`same_face`，review 对同侧几何报 `contact_same_side` 告警（不改机械判据）。electrode_build 后 review 还按两个电极团簇质心相对分子质心的 z 位移（器件 cell 输运轴 z）复核器件方位：同号报 `electrode_same_side`（共面/侧接触器件），异号记 `electrode_two_sides`，判不出记 `electrode_sides_unclear`；同样只标不改机械判据。注意不能用两质心方向的夹角判方位：两个团簇横向错开（分子长轴沿 x）时夹角虚大，m0-syn 实测 79.4° 会把同侧误判成 unclear。
  5. **自旋初值**（`spin.py`）：`spin_state()` 只产出 `none`（闭壳）/ `collinear`（开壳，FHI-aims 的 `spin` 关键字不接受数字，也不支持 noncollinear）；`spin_control_lines()` 写 `spin` + `fixed_spin_moment` + `default_initial_moment`；`map_molecule_moments`/`write_initial_moments`/`write_initial_charges` 处理分子替换后的磁矩/电荷映射（带电体系用 per-atom `initial_charge` 均分，不用 `override_initial_charge_check`——1103 版不认该关键字）。
  6. 写 `geometry.in`（tip + 分子 + tip）、`control.in`、`sub_aims.sh`、`input_summary.json`，并在 `saved_structures` 里放一份 review 用 `tips.xyz`。
- **collect 做什么**：
  1. `aims.out` 缺失 → `StageError`；必须出现 `Present geometry is converged`（或 `bfgs` 收敛标记），**未收敛拒绝采集**（「未收敛，拒绝采集」）。
  2. 必须存在 `geometry.in.next_step`（FHI-aims 弛豫终态的落盘别名）。
  3. 测量弛豫后金属–S 键长（`measure_au_s_bonds`）：左侧/右侧锚点的最近 Au 距离，记到 `relaxed_au_s_A`，与 `target_A` 比较给 `delta_A`。
  4. `contact_pinned` 记录 `pin_contact` 实际取值，后面判定时据此区分「固定接触」与「自由接触」两族。
  5. 存档：`molecule_tips`（kind=`molecule_tips`）。
- **资源**：`180 s + 30 s/atom`、`8 GiB + 0.10 GiB/atom`、ntasks 4、下限 900 s。
- **results 段**：`source`、`atom_count`、`relaxed_au_s_A`、`left_anchor`(元素/索引)、`right_anchor`、`contact_pinned`、`tip_element`、`anchor_element`、`relax_converged`、`relax_steps`、`relax_last_marker`、`relax_log_bytes`、`target_A`、`delta_A`。

### 2.A2 `electrode_build` —— 建电极（本地）

- **命令**：`smj stage electrode_build --run`（别名仍兼容 `au60_build`）；**本地阶段**（`needs_submit=False`），不提交 Slurm、不写 `sub_aims.sh`。
- **prepare 做什么**：
  1. 读上游 `aims_tip_relax/geometry.in.next_step`（`--geometry` 可覆盖），并**重新验一次上游收敛**（`aims.out` 里没有收敛标记 → `StageBlocked("上游弛豫未收敛，拒绝装配电极")`）。
  2. 选电极来源 `electrode.source`：
     - `library`（默认）：`resolve_cluster(...)` + `attach_fingerprint(geometry, species=element, surfaces="left+right")` 读 `<electrode.library_dir>/<element>/fcc111_nN/`。**库团簇的元素必须与 `electrode.element` 一致**，否则 fail-closed；库文件 `nlayers_suggested` 与配置 `nlayers` 不一致时只给 warning（方向/层数建错了要等几何闸门才发现，太晚）。
     - `builtin`（显式选）：按内嵌生成器造 56 + 4（或按 `au_per_electrode` 造 35）原子 site-304 团簇。**库文件不进 wheel 分发**；`au_per_electrode` 在 library 模式下被忽略。
  3. **几何装配**：保留 tip 端真实几何，两侧各接一个平台团簇，分子在 `strip_thiol_h` 已处理后直接吸附；`pin_contact` 的语义在此一并冻结。
  4. **写 metadata** `electrode_metadata.json`：`left_surface_indices`/`right_surface_indices`（**各 3 个，1-based**）、`left/right_backplane_indices`、`left/right_electrode_indices`、`final_atom_count`、`surface_rule="det-v1"`、`surface_fingerprint`（sha256 of `geometry.in`）、`surface_fingerprint_structural`（只算原子行）、`left/right_tip_index`、`electrode_source`/`electrode_element`/`electrode_a_lattice`/`library_cluster`、`parent_fingerprint`。AITRANSS 那六个 `$lsurc/$lsurx/$lsury/$rsurc/$rsurx/$rsury` 名字**不落 metadata**，由 `tcontrol.py` 组装 `tcontrol.in` 时从两侧的 3 个表面索引生成。
  5. 在 `saved_structures` 放 review 用 `electrodes.xyz`。
- **collect 做什么**：重新读 metadata，核对 `final_atom_count` 与 `geometry.in` 实际原子数（`count_aims_atoms`）一致，不一致 → `StageError`；存档 kind=`junction`；**说明**：若上游方位或 tip 层与库不一致，「自动连接核对」失败会自动登记到 `review`，不会把这个阶段判失败（见 §2.A3）。
- **资源**：本地阶段，不占集群预算（preflight 里记「不占预算」）。
- **产物**：`<run>/electrode_build/{geometry.in, electrode_metadata.json}`，另在 `saved_structures` 存档 `junction.xyz` / review 用 `electrodes.xyz`。

### 2.A3 `smj review` —— 结构复核与连接核对（A2 闸门）

- **命令**：`smj review [--stage DIR] [--approve --who NAME] [--accept-deviation FRAC] [--connection-check/--no-connection-check] [--png PATH] [--tcontrol PATH] [--no-figure] [--force] [--json]`（`--surface-check`/`--a2` 是更名前的隐藏旧开关）。
- **目的**：出科学结论之前确认「几何没漂、接触没错位、来源可追溯、自旋有一致性证据、热导同源」。
- **执行顺序（`review_run`）**：
  1. **自动登记**（`auto_connection_check: true`，默认）：先用 `a2.approve_connection_check(who="auto")` 做表面审计并写 `electrode_build/connection_check.json`，同时出连接核对图 `connection_check_viz.png`（侧视全景 + 左右表面沿轴视图，带表面索引标注；matplotlib 是可选依赖，缺了用 `--no-figure` 跳过出图只登记）。
  2. **结构几何**（`_structure_review` → `junction.validate.validate_junction_geometry`，§6.1 八条）：inputs / metadata / surface_valid / surface_side / contacts / anchor_aus / electrode_extent；连接核对留到第 4 步，不重复记结论。结果存 `review.structure`。
  3. **结构检查点**：`aims_tip_relax/review_tips.xyz`、`electrode_build/review_junction.xyz` 已写出但未签 → `info`；签过但几何已变 → `warning structure_check_stale`（本包不提供签署命令，未签**不是**错误）。
  4. **连接核对**（`_connection_check_review`）：读 `connection_check.json`；指纹有效 → `info`；缺记录且 `connection_check: true` → `error connection_check_missing`；审计不通过 → `error`（关掉核对的 run 降为 `warning`）；记录绑定的几何被改写 → `error connection_check_geometry_changed`（`--accept-deviation` 放宽后记 `warning …_deviation_accepted` 且 `accepted: true`）；无量化证据 → `error connection_check_stale_unquantified`。
  5. **溯源漂移**（`_provenance_review`）：`run_spec.json` 缺失/重建 → `warning`；`protocol_sha256` 不一致时：仅 `molecule.family` 变化 → `warning provenance_family_relabel`；分子文件哈希变了 → `error provenance_drift`；协议 schema 演进（共有键值全同）→ `warning provenance_schema_evolved`；其余 → `error provenance_drift`。
  6. **自旋**（`_spin_review`）：开壳层多重度/是否钉住总自旋/α·β 通道；TE.dat 不可读 → `error spin_te_unreadable`；判据族未校准 → `warning open_shell_uncalibrated`；有 Hirshfeld 分区时给出分子/接触/电极的逐原子绝对磁矩（`info`）。**只出展示字段与 warn/info，不改任何数值判定**。
  7. **热导**（`_thermal_review`，仅 C 链）：`thermal.json` 存在才看；缺证据 → `inconclusive`，热导与电子产物不混谈，电子 run 结论零变化。
  8. `finalize` + 写 `review.json`。
- **状态与退出码**：任一 `error` → `status: "blocked"`（退出码 1）；只有闸门型 `warning`（`connection_check_*`/`a2_*`/`provenance_*`/`ph_*`/`thermal_*`/`siesta_*`、`geometry_missing` 系列、`open_shell_uncalibrated`、`spin_channels_missing`）→ `status: "warning"`（仍算 ok）；其余 `passed`。
- **`review.json`**（schema `smj.review.v1`）：`run_id`、`status`、`ok`、`accepted`、`config`、`issues`、`errors`/`warnings`、`connection_check`、`structure`、`spin`、`thermal`、`review_path`、`written`；transiesta run 额外带 `backend`/`siesta`/`physics_verdict`。
- **手工补签**：`smj review --approve --who <名字>`（审计或出图不通过时直接拒绝、不写签署；必须先有 `--who`）；`--approve` 对 transiesta run 会报错（`--approve 仅适用于 AITRANSS 的连接核对`）。
- `review` 结论**不直接判分**：它写结构/一致性证据，物理分走 §2.A6 / §2.A7 的双轨判定。

### 2.A4 `aims_scf` —— 冻结几何静态 SCF

- **命令**：`smj stage aims_scf --run`（别名 `scf`）
- **目的**：给 `aitranss_te` 准备 `omat.aims`/`mos.aims`/`basis-indices.out` 三件输入 + 费米能级。
- **prepare 做什么**：
  1. 复制上游 `electrode_build/geometry.in`（**几何冻结**），并 `verify_parent_geometry` 核对 `parent_fingerprint` 与 `electrode_metadata.json` 一致（`--geometry` 覆盖时跳过并记 note）。
  2. 写 `control.in`（SCF 模板）：
     ```
     xc                 pbe
     vdw_correction_hirshfeld        # electrode.vdw=true
     relativistic       atomic_zora scalar
     KS_method          serial        # 必须；并行 KS 会让 omat/mos 格式不可复现
     occupation_type    gaussian 0.01
     mixer              pulay
     n_max_pulay        10            # = transport.n_max_pulay（金属建议 20-30）
     charge_mix_param   0.2
     sc_accuracy_rho    1E-5
     sc_accuracy_eev    1E-3
     sc_accuracy_etot   1E-6
     sc_iter_limit      500
     output             aitranss
     output             mulliken
     restart            aims.restart
     ```
     自旋：闭壳 `spin none`；开壳 `spin collinear` + `fixed_spin_moment`；`extra_outputs` 里 `spin_density` 只对开壳层允许（闭壳层写入即 `StageError`）。
  3. 电荷中和：`charge` 写进 `set charge <q>`；开壳层用「repeat」方案把净电荷按格点均摊（`set initial_charges` 逐原子，见 `spin.py`）。
  4. 写 `input_summary.json`（含 `spin`、`electron_count`、`extra_outputs`、`basis`）。
- **collect 做什么**（四件产物缺一不可）：
  1. `aims.out` 存在且非空、含 `Have a nice day`、含 `Self-consistency cycle converged`（否则「SCF 未收敛」）。
  2. **`mos.aims` 或 `alpha.aims`+`beta.aims`** 必须与实际自旋模式匹配；`basis-indices.out`、`omat.aims`、`wavefunctions` 逐个 `probe`/`problem`（缺失给出「先修 SCF 再跑 aitranss」的提示）。
  3. `extra_outputs: spin_density` → 必须产出非空 `spin_density.cube`；`hirshfeld` → 必须有 Hirshfeld 表，并按 3.0 Å 内锚点把原子分成 分子 / 接触 / 电极三段（`spin_partition`），写 `spin_partition.json` sidecar（schema `smj.spin-partition.v1`）。
  4. `software` 记 `parse_aims_versions` 解析出的版本/编译信息。
- **资源**：幂律 `4320 s × (N/132)^3.0`、`13.3 GiB × (N/132)^2.0`、ntasks 4、下限 1800 s（N=132 的锚点来自 BDT 体系）。
- **results 段**：`atom_count`、`normal_termination`、`scf_converged`、`has_basis_indices`/`has_omat`/`has_mos`/`has_alpha`/`has_beta`、`spin_unpolarized`、`basis_indices_bytes`/`omat_bytes`/`wavefunction_bytes`/`log_bytes`（开壳层再加 `spin_density_cube_bytes`）、`wavefunction_files`、`software`、`hirshfeld`（+`spin_partition` 路径）。

### 2.A5 `aitranss_te` —— AITRANSS 透射谱

- **命令**：`smj stage aitranss_te --run`（别名 `te`、`transport`）
- **prepare 做什么**：
  1. 读 `aims_scf/`（`--scf-dir` 可覆盖）+ `electrode_build/electrode_metadata.json`（`--metadata` 可覆盖）取六表面索引与 tip 索引。
  2. `_verify_geometry_chain`：`verify_parent_geometry` + 与 `electrode_build/geometry.in` 的结构指纹相等（只比原子行，容忍注释行）。
  3. 探 `basis-indices.out` / `omat.aims`（缺则 fail-closed）。
  4. **能量窗**：必须能从 `aims.out`/`scf.out`/`out` 解析出 efermi（`transport.resolved_window(efermi)`）；**窗口不跨 E_F 直接 `StageBlocked("能量窗未覆盖 E_F")`**；写 `tcontrol` 的 `$ener/$estep/$eend`（Ha 绝对）。
  5. `$nlayers`：配置 `electrode.nlayers` → 库 `nlayers_suggested` → 3 依次回退。
  6. 开壳层：`$nsaos` 取 `alpha.aims`；`$scfmo` 换成 `$uhfmo_alpha`/`$uhfmo_beta`；`$valence_electrons` 减 `charge`。
  7. 自能：`make_self_energy`，每侧 `metal_count//2`（含 tip）标记 `empty`；`metal_count<4` 或奇数直接拒绝（自能电极太小/半层无法分块）。σ 常量：**距 tip 最近的 3 个电极原子** 0.05 Ha、其余 6 个 0.10 Ha（分层按 `left/right_tip_index`，不按距离自动猜；`DEFAULT_SIGMA_NEAR/FAR`，**模型常数，不是收敛参数**，见 `junction/self_energy.py`）。
  8. 写 `tcontrol`、`self.energy.in`（Fortran `D` 指数格式）、`sub_te.sh`、`input_summary.json`；`$ulimit` 相关环境经 SSH 会话环境传播。
- **collect 做什么**：
  1. `TE.dat` 必须存在；`te.out` 按 `transport.require_te_out`（默认 true）校验——**0.2.6 起默认强制**，`false` 才放宽。
  2. `read_te_channels` 解析并检查「第 1 列 Ha 绝对 + 第 2 列 E−E_F eV」的能量单调性与数值有序；否则 `StageError`。
  3. 开壳层必须两通道，除非 `transport.allow_single_channel: true`（此时记 `single_channel_allowed`，判定时降级）。
  4. `max_transmission` 取 (α+β)/2（开壳）或单通道最大值。
  5. `software` 记 `parse_aitranss_versions`。
- **资源**：`2552 s × (N/132)^3.0`、`8.0 GiB × (N/132)^1.5`、ntasks 1（cpus 1，Aitranss 不做 OpenMP）、下限 1800 s。
- **results 段**：`points`、`te_bytes`、`max_transmission`、`transmission_channels`、`single_channel_allowed`、`energy_order`、`has_te_out`、`require_te_out`、`software`。

### 2.A6 `junction_analyze` —— Landauer 分析（本地）

- **命令**：`smj stage junction_analyze --run`（别名 `analyze`、`analysis`、`landauer`、`junction-analyze`）
- **目的**：把 `TE.dat` 变成 `G/G0`、`S(µV/K)`、`κ_e`、`ZT_e` 与结论素材。
- **prepare 做什么**：`analyze_te(te, temperature=transport.temperature, output=results_path)`；开壳层再加 `analyze_te_spin(...)` 存进 `result["spin"]`（通道/自旋分辨的 G、S、κ_e、Fano 因子，与 Hirshfeld 分区 `spin_partition.json` 交叉核对）。图：`plot_te(scale="log", png+pdf, annotate=True, result=...)`；**绘图失败只记 note，不失败**（matplotlib 是可选依赖，见 §10 第 26 条）。
- **公式**：
  - `L_n = ∫ (E−E_F)^n · T(E) · (−∂f/∂E) dE`（梯形积分，能量列取 eV 相对值）；**L0/L2 取绝对值、L1 保留符号**——Seebeck 的符号全看 L1（`landauer.py:241-243`）
  - `G/G0 = L0`，`log10(G/G0) = log10(L0)`
  - `S = 1e6 · (−L1 / (L0 · T))` µV/K
  - `κ_e = 1.602e-7 · (L2 − L1²/L0) · 2/(h · T)` pW/K
  - `ZT_e = 1 / ((L0·L2)/L1² − 1)`
  - 常数：`k_B = 8.6173324e-5 eV/K`、`h = 4.135667662e-15 eV·s`；开壳层两通道取平均（spike 语义）。
- **7 点免责**：`MIN_PRODUCTION_POINTS = 7`；`points ≤ 7` 时写 note「7 点样本免责: 仅验证管线, 非生产科学结论(_like 语义)」。
- **results.json 顶层**：`source`、`temperature_K`、`points`、`L0`/`L1`/`L2`、`log10_G_over_G0_like`（`_like` = 命名是项目近似：aitranss 的 T 以 G0 为单位且已含自旋简并，见 §8.1）、`S_uV_per_K`、`k_e_pW_per_K`、`ZT_electronic`、`fermi_nearest`、`thermal_window`、`fermi_quadrature`、`max_transmission`（`{E_Hartree, E_minus_Ef_eV, T}`）、`input_energy_order`/`reordered`、`negative_transmission_points`、`warnings`；开壳层再加 `spin`（`analyze_te_spin` 的分通道量）。图 `T_E.png`/`T_E.pdf` 与 `spin_partition.json` 是**并列产物**，不写进 results.json。
- **资源**：本地阶段。

### 2.A7 `smj report` —— 汇总与双轨判定

- **命令**：`smj report [--json] [--strict] [--force] [--no-checks]`；不在 `smj run` 里自动执行。`--force` 覆盖已存在的 `manifest.json`/`report.md`（默认两者已存在就跳过，跳过原因记在返回的 `skipped` 里）；`--no-checks` 不重算判据（沿用已有 manifest 的 verdict，首次生成时 verdict 为空）。
- **产物**：`<run>/manifest.json` + `<run>/report.md`（`report.md` 是 `manifest` 的渲染视图）；`generate_report` 返回 `{ok, run_id, manifest_path, report_path, manifest, report, written, skipped, stale_manifest, warnings}`。
- **章节**（10 节）：`0 概览`、`0.1 判定`、`0.2 结构复核 / 连接核对`、`1 阶段状态`、`2 输入摘要`、`3 资源估算`、`4 输运结果`（含 `4.1 自旋通道`）、`5 热导（声子）`、`6 失败原因`、`7 产物清单`。
- **两点版式细节**：`0.2 结构复核 / 连接核对` 只在 manifest 里有 review 记录时才输出（没跑过 `smj review` 的 run 不会有这一节）；`transport.backend: transiesta` 的 run 由 `siesta/report.py` 渲染，整份报告版式不同（见 §2.B8）。
- **判定两轨**：
  - 工程轨：`passed` / `failed`（跑完没跑完）；
  - 科学轨：`physics_verdict` 只有 `passed` / `failed` / `inconclusive` 三值；`no_applicable_gate` 是 `inconclusive_criteria` 里的标记字符串，`not_applicable` 是逐条 check 的 `applicable=False` 字段（见 §6.2、§6.3）。
- **判据复算与"过期 manifest"**：manifest 里带判据指纹 `judgment.sha256`（`verdict.py` + `checks.py` + `siesta/report.py` 及 `junction/*.py` 全目录的源码哈希，按相对 `smj/` 包根的路径入账，schema `smj.judgment.v2`）。指纹与旧 manifest 不一致时**自动重建**并在 `warnings` 里写「manifest 已过期（…），已按当前判据重建」——判据实现变过，旧判定一律不复用。`run_spec.json` 缺失时用当前配置重建 manifest 并标 `reconstructed=true`。
- **返回码**：默认写成功就是 0（`ok` 恒 true，除非抛异常）；**`--strict`** 才是 CI 门槛：物理 `failed`、工程未通过、error 级判据 > 0、或 status ∈ {`blocked`, `failed`} 时返回 1；`warning` **不**阻断（warning 只让物理轨变 `inconclusive`）。
- **`--json`**：输出整个返回 dict（含 `manifest`），供上层脚本消费，不是只给 manifest。
- **缺数据不编**：`TE.dat` 缺失（或存在但解析失败）时 `evaluate_run_criteria` 直接返回一条 error 级 `te_present`（`missing=True`），物理轨归约为 `inconclusive`（`missing_evidence`），绝不写成「支持 H0」；还没走到 `collected` 的阶段由 `run_incomplete`（engineering/error）兜住。

---

## 2.B B 链：SIESTA / TranSIESTA 逐步详述

### 2.B0 配置与前置（模板不含，需手写）

```yaml
transport:
  backend: transiesta          # 切换三条链的关键键
  temperature: 300.0
  energy_window: [-2.0, 0.005, 2.0]   # 必须 eV 相对 E_F；B 链禁用 ener/estep/eend 与 Hartree 口径
siesta:
  mesh_cutoff_ry: 300.0
  smearing_ev: 0.025
  scf_tolerance: 1.0e-4
  force_ev_ang: 0.02
  electrode_kgrid: [1, 1, 12]
  device_kgrid: [1, 1, 1]
  spin: unpolarized             # unpolarized | collinear
  molecule_vacuum_ang: 10.0
  relax_steps: 200
  scf_steps: 300
  basis:                        # 元素 → PAO 档位（SZ/DZ/SZP/DZP/TZ/TZP）
    Au: DZP
    S: DZP
  pseudopotentials:             # 元素 → .psf/.psml 路径
    Au: pseudos/Au.psml
    S: pseudos/S.psml
  device_mixing_weight: 0.1     # 可选；写了才写 SCF.Mixer.Weight
  tbtrans_kgrid: [1, 1, 1]      # 可选；缺省沿用 device_kgrid
  electrode:                    # 可选；周期电极几何覆盖
    a_lattice: 4.07823
    in_plane: [3, 3]
    principal_layers: 1
    slab_layers: 4
    movable_layers: 1
  contact:                      # 可选；smj contacts plan 生成
    left:  {motif: flat, site: fcc}
    right: {motif: flat, site: fcc}
    gap: 8.4
  electrode_reuse: <另一 run 的 siesta_electrode 目录>
  reuse_relax_from: <另一 run 的 siesta_junction_relax 目录>
  reuse_scf_from: <另一 run 的 transiesta_scf 目录>
  dscf:                         # 可选段；只认 enabled / cation_multiplicity / anion_multiplicity
    enabled: true               # 打开后才出现 molecule_dscf 阶段
```

- **合法键**（`config.py:1194-1202`）：`DEFAULTS` 的 10 个（`mesh_cutoff_ry`、`smearing_ev`、`scf_tolerance`、`force_ev_ang`、`electrode_kgrid`、`device_kgrid`、`spin`、`molecule_vacuum_ang`、`relax_steps`、`scf_steps`）+ `electrode`、`contact`、`pseudopotentials`、`basis`、`tbtrans_kgrid`、`electrode_reuse`、`device_mixing_weight`、`reuse_relax_from`、`reuse_scf_from`、`dscf`。其余键在 **load 阶段**就报 `ConfigError("未知 siesta 配置字段: ...")`。**模块名 `siesta/5.4.2-gpu-netcdf` 是代码常量（`siesta/stages.py:27` `MODULE`），不是配置项**，写进 yaml 反而会报未知字段。
- **校验**（`siesta/stages.validate_settings`）：`siesta` 出现但 backend 不是 `transiesta` → 报错；`device_kgrid` 的 kz 必须为 1，横向 k 点必须与 `electrode_kgrid` 一致；`spin ∈ {unpolarized, collinear}`；`basis` 每元素 ∈ {SZ,DZ,SZP,DZP,TZ,TZP}；赝势后缀 `.psf`/`.psml`；`mesh_cutoff_ry` 等标量必须正且有限；`scf_steps`/`relax_steps` 正整数；`device_mixing_weight ∈ (0,1]`。
- **每阶段公共协议**（`SiestaStage.prepare`）：写 FDF + `geometry.json` + `protocol.json` + `input.sha256`；`sub_siesta.sh` = `#!/bin/bash -l` + `#SBATCH`（`job-name`=阶段名、`ntasks`/`partition`/`time`/`mem`/`gres`/`account`/`qos` 全部取自 `cluster` 段，缺省跳过）+ `set -eo pipefail` + `trap` 写 `.dsh_done` + `module load <MODULE>` + `ulimit -s unlimited` + 计算命令；`collect` 先 `verify_files` 校验 input/output 两份 sha 清单再解析（篡改/串档直接拒收）。
- **环境**：`smj verify` 会检查 `siesta`/`tbtrans` 二进制；`preflight` 用 `<name> -v` 核对版本号与 `tbtrans` 编译信息里的 `NetCDF-4 support`（TBtrans 写谱依赖），slurm-ssh 模式下还会 `scontrol show partition` 确认分区存在。

### 2.B1 `molecule_opt`（SIESTA 版）

- 立方超胞，四边留 `molecule_vacuum_ang = 10.0 Å`；Γ 点；CG 弛豫，`MD.MaxForceTol = siesta.force_ev_ang (0.02)`。
- `NetCharge`；**仅当** `molecule.fixed_spin_moment` 非空（且为开壳层）才写 `Spin.Fix true` + `Spin.Total M−1`；`DM.InitSpin` 来自 `molecule.initial_moments`（1-based）。
- **collect**：`read_relax` 要求**最终约束最大力 ≤ force_ev_ang + 5×10⁻⁷**；`opt.xyz` 按原始原子顺序写出并附 `anchor_ids`/`original_ids`；固定自旋时额外校验 `|最终磁矩 − (multiplicity−1)| ≤ 0.02`（`protocol["fixed_spin"]` 为真才查）。
- 产物：`opt.xyz`、`molecule.json`。

### 2.B2 `molecule_dscf`（可选，ΔSCF）

- 只有 `siesta.dscf.enabled: true` 且 backend 为 `transiesta` 时才进入阶段序列。
- 三个连续单点：**中性 / 阳离子 / 阴离子**（serial，非数组作业）；多态中任一 multiplicity>1 即 `spin collinear` + `Spin.Fix`/`Spin.Total`。
- **collect**：逐态核对几何漂移 ≤ `POSITION_TOLERANCE_A`；要求日志/OUTVARS 里有**立方 Madelung 修正证据**，非立方胞时退回解析 `analytic_madelung_eV`；解析总能量与 `Emadel` 写 `dscf.json`（schema `smj.siesta-dscf.v2`——`siesta/report.py` 严格校验该 schema）。
- `clean` 会删各态的 DM/XV/CG/TSDE，只留能量与日志。

### 2.B3 `siesta_electrode` —— 周期性电极主层

- `build_electrode` 造 Au(111) **主层**（principal layer），`electrode_kgrid [1,1,12]`；`MD.Steps 0` + `SaveHS` + `TS.DE.Save` + `WriteMullikenPop 1`。
- **collect**：检查 `electrode.HSX` 与 restart 文件；写 Mulliken 体相电荷与层间散布（这组数后面是 §6 屏蔽判据的参照）；`electrode.json`。
- **复用**：`siesta.electrode_reuse` 指向另一个已 collected 的电极目录时，校验版本、`scf_converged`、文件摘要一致后直接拷贝——电极是同一体系时可省掉一次 12 点 k 网格自洽。

### 2.B4 `siesta_junction_relax` —— 器件几何

- 用 `opt.xyz` 的锚点 + 电极几何 `build_device`（硫醇盐锚自动去 S–H，与 A 链同语义）；固定锚定原子（`fixed_ids` constraints），`DM.InitSpin` 按 `original_to_device` 重映射。
- `protocol.json` 记：`force_ev_ang`、`opt_xyz` 摘要、`electrode.HSX` 摘要、电极几何摘要（三者任一变化都不能跨 run 复用）。
- **复用**：`siesta.reuse_relax_from`。
- **collect**：`read_relax` 力门；`inspect_device` 的接触报告必须 `passed`（否则 `StageError`）；对齐位置后写 `final_geometry.json` + `contacts.json` + `relax.json`。

### 2.B5 `transiesta_scf` —— 开边界自洽（零偏压）

- 复制 `electrode.HSX`/`electrode.TSDE`；`_open_boundary` 写出的开边界块（`TS.Voltage 0.0 eV` 即零偏压）：
  ```
  SolutionMethod            transiesta
  TS.Voltage                0.0 eV
  SaveHS                    true
  TS.DE.Save                true
  TS.Elecs.Neglect.Principal false
  TS.Elecs.Gf.Reuse         false
  %block TS.Elecs
    Left
    Right
  %endblock TS.Elecs
  %block TS.ChemPots
    Equilibrium
  %endblock TS.ChemPots
  %block TS.ChemPot.Equilibrium
    mu 0.0 eV
    contour.eq.pole.N       100
  %endblock TS.ChemPot.Equilibrium
  ```
  每个电极块再带上 `semi-inf-dir -a3` / `+a3`（左右对应）、`elec-pos first`（指向电极第一原子）、`chem-pot Equilibrium`。
- **prepare 校验**：`contacts.json.passed` 必须为真、电极 HSX 摘要与 `protocol.json` 一致；`siesta.reuse_scf_from` 要求 `scf_converged` + `open_boundary_converged` + 相同自旋 + 几何/接触摘要一致。
- **collect**：`device.TS.HSX`/`device.TSDE` 必须存在；`open_charge` 总量；**Mulliken 层屏蔽报告**（预注册判据：最外两层器件 Au 与周期性电极 Mulliken 均值的偏差 ≤ `SCREENING_TOLERANCE_E = 0.05 e`，且电极层间散布 ≤ 0.05 e）；写 `scf.json`：`open_boundary_converged`、`target_charge_e`/`charge_e`/`charge_deviation_e`、`chemical_potentials_ev`、screening 报告。
- 这是 B 链唯一的自洽重活；也是唯一出现 `semi-inf` 的阶段。

### 2.B6 `tbtrans_te` —— 透射谱

- **prepare**：要求开边界 SCF 已收敛；核验 `device.TS.HSX`、电极/几何/接触摘要；E_F 必须有限；铺 `ElectronicTemperature`（= `siesta.smearing_ev`）；能量窗取 `transport.relative_window` 的显式格点写 `energies.dat`；`tbtrans_kgrid` 的 kz 强制 1；写 `tbtrans.fdf`（`TBT.HS device.TS.HSX`、`TBT.k`、spectrum contour、`%include transiesta.fdf`）与 `tbtrans-input.json`+摘要。
- **collect**：`normalize_spectra` 归一化（unpolarized / collinear 两种形状），核验能量格点与请求一致，写 `transmission.tsv`（`T_per_spin` 或 `T_up`/`T_down` 两列）与 `spectrum.json`。

### 2.B7 `junction_analyze`（SIESTA 版）

- 本地阶段：`conductance()` 用费米导数权重做 Landauer 积分；`results.json` 标 `backend="transiesta"`、`physical_verdict="inconclusive"`（**B 链的数值判定不在这个阶段**，见 §2.B8）；画通道谱。
- 需要 matplotlib（出图；`pip install -e .[plot]` 或 `.[siesta]`，缺了只跳过图）。

### 2.B8 `smj review` / `smj report`（SIESTA 分支）

- `review` 走 `siesta.report.evidence(run_dir, state, config)`，不是 A 链的 anatomical review：逐阶段收集证据并出 issue——阶段未 collected、上游摘要变化、协议不符、`contacts.json.passed != true`、`open_boundary_converged != true`、`results.backend != "transiesta"`、`dscf` schema 不是 `smj.siesta-dscf.v2`、`kconv.json` 缺 `passed`。
- **`_physics_verdict`（机械判据，不做科学裁决）**：
  ```
  screening.status == "failed"  or  kconv.passed is False   → failed
  screening.status == "passed"  and kconv.passed is True    → passed
  两个证据缺失/未生成                                         → inconclusive
  ```
  文案：屏蔽判据未通过 / 横向 k 点相对变化超过容差 / 屏蔽证据缺失 / 横向 k 点收敛证据尚未生成。
- `report` 写 `manifest` schema `smj.report.v1`（backend=`transiesta`），含 `stages`/`issues`/`contacts`/`scf`/`transport`/`dscf`/`kconv`/`physics_verdict`。
- **报告版式**（`siesta/report.py.render`，与 A 链那 10 节不同）：标题 `# <run> 零偏压电子输运报告` → `## 阶段与采集证据`（阶段表 + 证据）→ `## 最终接触结构`（有 contacts 时）→ `## ΔSCF 电离势 / 电子亲和（气相垂直）`（有 dscf 时，含 IP/EA/U 与三态表，并显式提醒这是气相垂直量、不是器件里的充电能，Makov–Payne 领头项记作 `Emadel`）。
- **注意**：`molecule_dscf` 的 ΔSCF 偏差、`contacts.json` 的接触计划、`kconv` 的 k 点收敛三者都只是**证据**；B 链的 `passed` 目前只覆盖「屏蔽 + k 点」两件事，不覆盖 ΔSCF 与整体物理可信度（`inconclusive` 是常态）。

---

## 2.C C 链：声子热导逐步详述

### 2.C0 配置与前置（模板不含，需手写）

```yaml
thermal:
  enabled: true                 # 不写 true 则 smj thermal 直接拒绝
  temperature: 300.0            # yaml 键是 temperature；null = 继承 transport.temperature
  lead_fc: auto                 # auto = 使用随包的 Au(111) 力常数资产
  electrode:
    a_lattice: 4.078230
    in_plane: [3, 3]
    layers: 4
    device_layers: 2
    vacuum: 20.0
    au_s_distance: 2.35
    gap: 8.4
  fc:
    displacement: 0.01          # Å，中心差分
    array_parallel: 8           # sbatch 数组并发
    array_time_limit: "06:00:00"
    memory: "12G"
    sc_accuracy_forces: "5E-3"
    relax_force_threshold: "1.e-2"
    k_grid: [3, 3, 1]
  negf:
    eta_meV: 0.05
    energy_step_meV: 0.05
    band_top_meV: 19.5
```

- C 链**独立于六阶段链**：`smj thermal` 自己的四阶段序列，`smj run` 不会碰它。
- 力常数资产：`smj lead-fc --show` 查看、`smj lead-fc --export DIR` 导出 `lead_fc.npy` + `lead_fc.json`。
- 电极侧力常数是**预计算资产**（Au(111) 体相，3×3×6 层、Γ 点、54 个 SCF 的有限位移），不是每轮现算。

### 2.C1 `thermal_device` —— 建周期板器件（本地）

- `DeviceSpec` 来自 `thermal.electrode`：`a_lattice`、横向 3×3、`layers 4`、`device_layers 2`、真空 20 Å、`au_s_distance 2.35`、`gap 8.4`、元素/锚定元素、`strip_thiol_h`、`freeze_outer_layers`。
- `phonon.device.build_device`：去 S–H 后把分子挂到两片 Au(111) 周期板之间，横向胞与电极一致。
- **collect** 校验原子数与 `device_indices` + `lead_indices` 的分区恰好覆盖全部原子，并报 `n_displacements = 6 × N_dev`（N_dev=54 时 324 点）。

### 2.C2 `thermal_relax` —— 周期板弛豫

- FHI-aims BFGS，`k_grid (3,3,1)`（kz=1）、`compute_forces` + `final_forces_cleaned`（与电子链不同：**热导弛豫要力输出**）。
- 外层用 `constrain_relaxation` 固定（来自 `thermal_device` geometry）；`tcontrol` 走 `junction.tcontrol.make_control`：`xc pbe`、`THERMAL_OCCUPATION_WIDTH_EV`、`force_threshold = thermal.fc.relax_force_threshold`、`sc_accuracy_forces`、`sc_accuracy_rho 1E-4`、`charge_mix_param 0.35`、`n_max_pulay 20`。
- 产物：`aims.out`、`geometry.in.next_step`。

### 2.C3 `thermal_fc` —— 力常数（Slurm 数组作业）

- 6×N_dev 个中心差分位移（N_dev=54 → **324 点**），一次 `sbatch --array` 提起；每任务目录 `fc/NNNN/`：`geometry.in` + `control.in` + **`aims.out`** + `forces.json` + `.done`（模板注释见 `junction/templates/sub_thermal_fc.sh`）。
- 辅助脚本只有标准库：`apply_displacement.py`、`extract_forces.py`、`concat_forces.py`（避免远端 python 依赖）。
- 同一套金属板混合参数（混金属板、`charge_mix_param 0.35`）保证位移与弛豫同口径。
- **collect**（`stages/thermal_fc.py:127-171`）：用远端 `forces_all.json` 拼装器件区力常数 `force_constants.npy`，读远端 `fc_summary.json` 的逐槽位收敛证据（`{slot, converged, n_cycles}`，没有该文件时 `scf_converged=None` 兼容旧 run）。**本阶段不做 ASR**：只有器件行，求和必然不闭合，ASR 留到 `thermal_analyze` 按完整矩阵算；`fc_summary.json` 由远端的 `concat_forces.py` 写，不是 collect 写。缺槽位/SCF 未收敛视组装结果报错，并提示重跑。
- **重跑**：`smj thermal --retry 17,203`（下标）或 `missing`/`not-converged`/`unknown`（从 `fc_summary.json` 读）；重跑后收尾自动重拼 `forces_all.json`。

### 2.C4 `thermal_analyze` —— T_ph 与 G_ph（本地）

- 拼装 3N×3N 力常数（器件行来自 DFT，电极行用冻结的 `lead_fc`）；质量加权动力学矩阵 `D = K / sqrt(m_i m_j) × (0.0646542)²`（eV²）；电极取单主层 `D11`，用 López-Sancho 退耦求表面格林函数；Caroli 公式 `T_ph = Tr[G^r Γ_L G^a Γ_R]`；`N_k = 1`（D10）；Landauer 积分出 `G_ph`。
- **三道 fail-closed 自检**：带顶必须为零（宽带顶 19.5 meV 以上 T ≤ 1e-6）、声学支 `T_ph(ω→0)` ≤ 3、`G_ph` 不得超过 `3 G_Q`。
- **ASR 只看器件行**（`thermal.fc` 的电极行是冻结资产，不参与 ASR 判定）。
- `ZT_total = ZT_e / (1 + G_ph/k_e)` 只作报告，**不参与 gate**。
- 产物：`thermal.json`（schema `smj.thermal.v1`）、`environment.json`、`thermal_spectrum.png`、`thermal_conductance_vs_temperature.png`；`--sensitivity` 用已有 `force_constants.npy` 扫 η 与能量步长（不碰集群），写 `sensitivity.json` 并给 η→0 外推。
- **验收**：`smj thermal-compare ...`（跨 run 比 `thermal.json`，先比协议：η/能量步长/温度/电极力常数任一不一致即列出，`--strict` 直接失败，D15「跨协议＝换方法」）。

---

## 2.5 前处理：`ensemble` / `variants` / `species`

### `smj ensemble` —— 构象分支

- `smj ensemble --smiles SMILES [--dir ensemble] [--n 20] [--keep 3] [--seed 42] [--rmsd-tol 0.25] [--run-root run] [--report]`：RDKit ETKDGv3 嵌入 → MMFF94s 粗筛 → **重原子 RMSD 0.25 Å** 去重（`conformers.DEFAULT_RMSD_TOL`），保留 top-k，写 `ensemble.json` + `run_ensemble.sh`（每行自带 `--run-dir` 隔离），跑完用 `--report` 汇总。`--report` 模式只读已有 run。
- 不参与自动流程：它只是把候选构象写成多个 run 的输入目录，每个 run 独立走六阶段。

### `smj variants` —— 化学态对照臂

- `smj variants --xyz FILE [--dir variants] [--kind both|thiolate|aucap] [--charge 0] [--multiplicity 1] [--anchor S] [--au-distance 2.40]`；用 `build_variants(...)`（`variants.py:182`，没有 `prepare_variants`）生成「锚定化学态」对照臂（硫醇盐 vs 金帽），写 `variants.json`（含口径 caveat），用于**实验性对照**。
- 每个臂是独立 run，**不要混进生产结果**（AGENTS.md：对照只作建议）。

### `smj species` —— species 目录审计

- `smj species --dir DIR [--xyz FILE | --elements S,C,H,Au] [--label light] [--out species.json] [--json]`；核对「真实基组档位」与「文件名/档位声明不一致」的坑，逐元素输出 `tier`、`basis_functions`、`max_angular`、`sha256`（另给 warnings）。
- CI 一致性检查入口：同一份 species 目录在不同机器上哈希一致，才是可复现的前提。

---

## 2.6 接触与 k 点：`contacts` / `siesta-kconv`

### `smj contacts plan`

- `--motif`（**必填**，`flat|adatom|trimer|pyramid` 逗号分隔）、`--height`（**必填**，Å 逗号分隔）、`--site`（仅 flat，`top|bridge|fcc|hcp`，缺省 top）、`--side left|right|both`（默认 both）、`-o/--out DIR`（默认 `scan/`）、`--max-variants`（默认 32）。
- **只写变体配置 + `scan.json`，不提交**；`SCHEMA="smj.siesta-contacts.v1"`、`CONTACT="siesta.contact"`。

### `smj contacts compare`

- 读 `scan.json` 或直接读多个 run，输出 `intended` vs `achieved` 接触矩阵（族/位点/高度）、`G/G0`、`E_F`、协议指纹。
- `migrated` 与 `protocol-differs` 不参与分组统计（先比协议，方法不同没有意义）。

### `smj siesta-kconv`

- `smj siesta-kconv BASE REFINED [--tolerance 0.01] [--out F] [--json-out F] [--strict]`：比较两 run `junction_analyze/results.json` 在 E_F 处 `G/G0` 的相对变化；输出 `smj.siesta-kconv.v1`，B 链 `passed` 必须先有这个证据。
- 「数值收敛检查，不构成实验有效性证据」——文档与输出里都这么写。

---

## 2.7 复核与对照：`analyze` / `plot` / `pdos` / `spin` / `audit` / `verify`

| 命令 | 语义 |
|------|------|
| `smj analyze` | 独立复核：从 `aitranss_te/TE.dat` 重算并覆盖 `results.json`；`--force` 才覆盖已有结果，`--plot [PATH]` 顺带出图；run 目录取自配置（`config.run_dir`），**不接受位置参数** |
| `smj plot` | 统一版式画 `T(E)`，多输入默认叠加；`--layout panels` 每 run 一 panel |
| `smj pdos` | 分组 PDOS；数据不足时明确失败（不静默出空图） |
| `smj spin` | 只读汇总：自旋通道、`Sα − Sβ`、Hirshfeld 分区（需 `extra_outputs` 证据） |
| `smj audit` | 本地一致性：只看 `state.json` 与 run 目录，不重算 |
| `smj verify` | 安装自检 8 项：`python`≥3.10、`pyyaml`、`numpy`、`junction-kernel`（AITRANSS 内核可导入）、`kernel-provenance`（`junction/PROVENANCE.json` 台账 sha256 与磁盘一致）、`templates`（`sub_g16.sh`/`sub_aims.sh`/`sub_te.sh`）、`stages`（`STAGE_ORDER` 全部可导入）、`legacy-stages`（退役阶段模块仍在，warning 级）；**不查任何二进制与 species 目录** |

---

## 3. 默认参数总表

> 「默认」= **smj.yaml 不写该键时生效的值**（数据类默认）。

### 3.1 `run`

| 键 | 默认 | 含义 |
|----|------|------|
| `name` | **必填**（`smj init` 缺省取目录名 slug） | run 名（与 `dir` 分开）；缺 `run.name` 直接 `ConfigError` |
| `dir` | `.` | 阶段目录根（运行目录 = `<run.dir>/<run.name>`） |
| `mode` | `slurm-ssh`（模板写 `dry-run`） | `dry-run` / `local` / `slurm-ssh` |
| `clean` | `false` | prepare 时清理该阶段上次产物 |
| `keep_going` | `false` | 某阶段失败后继续后续阶段 |

### 3.2 `molecule`

| 键 | 默认 | 含义 |
|----|------|------|
| `xyz` | `null` | 输入分子；不写且不传 `--xyz` 时 `molecule_opt` 直接 `StageBlocked`「未指定分子结构：请在 smj.yaml 设 molecule.xyz，或传 --xyz <文件>」（不会自动找 `molecule.xyz`） |
| `charge` | `0` | 总电荷（任意整数；算出的电子数 ≤ 0 时 `molecule_opt` 拒绝） |
| `multiplicity` | `1` | 自旋多重度 |
| `initial_moments` | `null` | 1-based 原子号 → μB |
| `fixed_spin_moment` | `not broken_symmetry` | 是否固定净磁矩 |
| `broken_symmetry` | `false` | 破缺对称性初猜 |
| `opt_engine` | `aims` | `aims` / `gaussian` |
| `opt_functional` | `pbe` | 优化泛函 |
| `opt_basis` | `light` | 基组档位 |
| `opt_force_threshold` | `1.e-2` eV/Å | 最大力分量 |
| `method` / `basis` | `b3lyp` / `6-31g(d)` | Gaussian 分支路线 |
| `family` | `null` | 体系族（判定用，见 §6.2） |
| `stable_check` | `false` | 是否做稳定性检查（Gaussian） |
| `route_extra` | `""` | 追加到 Gaussian 路由行 |
| `basis_file` | `null` | 临时基组文件（Gaussian `gen`） |
| `freq` | `true` | 是否做振动分析（引擎支持时） |

### 3.3 `electrode`

| 键 | 默认 | 含义 |
|----|------|------|
| `source` | `library` | `library` / `builtin` |
| `element` | `Au` | 电极元素 |
| `a_lattice` | `null`（用 fcc(111) 登记值） | 晶格常数 |
| `library_dir` | `null`（按 species 路径推） | 库目录 |
| `library_cluster` | `DEFAULT_CLUSTER` | 团簇名 |
| `left_anchor` / `right_anchor` | `S` / `S` | 元素名或 1-based 索引 |
| `au_tip_distance` | `2.35` Å | 初始 Au–锚 距离 |
| `anchor_au_s_target` | `null` | 非空则把锚–Au 拉到该值 |
| `pin_contact` | `false` | 固定接触原子 |
| `tip_direction` | `open_face` | `open_face` / `axis` / `lone_pair` / `sandwich` |
| `strip_thiol_h` | `null` | `null` 自动 / `true` 强制 / `false` 保留 |
| `vdw` | `true` | A a.u. 的 vdW |
| `nlayers` | `null`（库建议） | 电极层数 |
| `au_per_electrode` | `30`（上限 30，按完整原子层截断→35 原子/侧；`null` = 完整 60/侧；仅 builtin，模板里是注释行） | 每侧原子数 |
| `relax` / `relax_force_threshold` / `relax_freeze` | `false` / `1.e-2` / `backplane` | 仅 legacy `au_relax` |

### 3.4 `transport`

| 键 | 默认 | 含义 |
|----|------|------|
| `backend` | `aitranss` | `aitranss` / `transiesta` |
| `temperature` | `300.0` K | 电子温度 |
| `energy_window` | `[-2.0, 0.005, 2.0]` | eV 相对 E_F 的 `[起, 步, 止]`，801 点 |
| `energy_window_unit` | `eV` | `eV`（相对）/ `Hartree`（绝对） |
| `ener`/`estep`/`eend` | `null` | Ha 绝对覆盖，优先级最高 |
| `require_te_out` | `true` | AITRANSS 是否强制 `te.out` |
| `allow_single_channel` | `false` | 开壳层是否允许单通道 |
| `extra_outputs` | `()` | `hirshfeld` / `spin_density` |
| `occupation_width` | `0.01` eV（金属建议 0.05） | 高斯展宽 |
| `charge_mix_param` | `0.2`（固定自旋建议 0.05） | 混合系数 |
| `n_max_pulay` | `10`（建议 20–30） | Pulay 历史 |

### 3.5 `cluster`

| 键 | 默认 | 含义 |
|----|------|------|
| `host` / `user` / `port` | 无 / 无 / `22` | SSH 目标 |
| `key` | 无（用 ssh agent/默认密钥） | 私钥 |
| `remote_root` | `~/smj-runs` | 远端工作根 |
| `partition` | 无（必填于 slurm-ssh） | Slurm 分区 |
| `ntasks` | 无（按阶段回退） | 默认核数 |
| `gres` / `account` / `qos` | 无 | 可选 |
| `time_limit` / `mem` | `null` | 覆盖 `#SBATCH --time/--mem`。SiESTA 阶段直接用这两个值（`null` 就整行省略，**没有**内置 02:00:00/16G 回退）；A 链 `context.stage_env` 的回退才是 `cluster.time_limit or 02:00:00`、`cluster.mem or 16G` |
| `species_dir` | 无（**关乎基组，务必显式配置**） | FHI-aims species |
| `poll_seconds` | `60.0` | 状态检查周期 |
| `timeout_hours` | `6.0` | `--wait` 超时 |
| `env` | `{}` | `g16root` / `g16_module` / `aims_bin` / `aims_ld_module` / `aitranss_bin` / `mkl_lib` |

### 3.6 `paths` / `review`

| 键 | 默认 | 含义 |
|----|------|------|
| `paths.templates` | `null`（用内置模板） | 自定义模板目录 |
| `paths.species_defaults` | `null` | 回退 species 目录 |
| `review.connection_check` | `true` | 是否做连接核对 |
| `review.connection_check_deviation` | `0.15` | 索引偏差容差 |
| `review.auto_connection_check` | `true` | 自动登记（不需人工签收） |
| `review.accept_deviation` | `null`（= 取上面 0.15） | 签收时的偏差 |
| `review.require_two_sides` | `false` | 开：复核要求电极团簇分居分子两侧（同侧/判不出 → error，review blocked） |

---

## 4. 执行模型（状态机）

### 4.1 四个动作

| 动作 | 命令 | 做什么 | 绝不做什么 |
|------|------|--------|-----------|
| prepare | `--prepare` | 生成**本阶段**输入（读上游产物、校验、写文件、估算资源、写脚本） | 不提交、不等待、不解析 |
| submit | `--submit` | 把已 prepared 的作业投出去 | 不 prepare（缺输入直接拒绝） |
| wait | `--wait` | 轮询作业状态 | 不 collect、不重提 |
| collect | `--collect` | 回取产物并按阶段语义**链式校验**，把 `results`/`outputs_sha256`/状态写进 `state.json`（**没有 `collect.json`**） | 不补算、不猜缺失产物 |

`--run` = `prepare → submit → wait → collect`。**不带任何动作 flag 也是 `--run`**（`smj stage <stage>`、`smj thermal --stage <s>` 同义）。本地阶段（`electrode_build`、`junction_analyze`、`thermal_device`、`thermal_analyze`）只有 prepare/collect 两个真动作：对它们 `--submit`/`--wait` 会抛 `StageError`「阶段 %s 是本地阶段，无需提交（直接 --run 或 --collect）」并退出 1；`--run` 自动跳过这两步。

### 4.2 状态

| 状态 | 含义 | 谁写 |
|------|------|------|
| `pending` | 未开始 | 初始 |
| `prepared` | 输入已写好，等提交 | prepare（`dry-run` 就停在这里） |
| `submitted` | 已投，未确认 | submit |
| `submit_unknown` | 提交结果不明（SSH 断/超时），**不重复提交** | submit |
| `waiting` | 作业在跑 | wait（`--wait` 超时也留在这里） |
| `finished` | 作业结束但未解析 | wait 收到 job-state 0 |
| `failed` | 失败（提交拒/作业失败/采集失败） | runner |
| `collected` | 产物已解析 | collect |
| `skipped` | 显式跳过 | 人工/上游跳过 |

**完成态** = `finished` / `collected` / `skipped`（`DONE_STATUSES`）。链式推进时 `collected` 与 `skipped` 直接跳到下一阶段；`submitted`/`waiting`/`finished` 会先等或补 collect；`submit_unknown` 直接中断并要求人工确认（防止双提交）。

### 4.3 三种运行模式

| 模式 | 行为 |
|------|------|
| `dry-run` | `prepare` 之后停（生成全部输入与脚本，不提交）；`submit` 拒绝；`preflight` 不查二进制与许可 |
| `local` | 在本机直接跑 `sub_*.sh`（`.dsh_done` 哨兵或进程退出码），适合小体系/调试 |
| `slurm-ssh` | `ssh host sbatch` 提交，`--wait` 轮询 `squeue`/`sacct`，`--collect` 先用 `scp` 回取（`transport.py` 只依赖 ssh/scp，不用 rsync）再解析 |

### 4.4 退出码与边界语义

| 码 | 含义 |
|----|------|
| 0 | 全链完成 |
| 1 | 有失败阶段（`failed`）或 collect 失败 |
| 2 | 未完成：仍有 `waiting`/`submitted`/`finished` 未 collect（`wait` 超时也会这样退出，**不是失败**） |

- **`submit_unknown` 不是失败**，但也**绝不自动重投**：它意味着「可能已经提交了」，重投会双算。
- **collect 缺件**（远端回取后 `download["missing"]` 非空）→ `StageError`，状态停在 `finished`，补件后再 `--collect`。`collect_failed=True` 只由 `--run` 的收尾采集（`_collect_after_job`）写入；单独 `smj stage <s> --collect` 失败只抛错、不改状态标记。
- **collect 校验失败不自动清理产物**：保留已回取的原始文件供排障（旧口径「解析失败即清空」已取消）。
- **`--force`**：允许重跑 `collected`/`finished` 的阶段、允许覆盖已有 `run_spec`（并留 `run_spec.previous.json`）、允许 `--prepare` 覆盖目录。
- **`--from` / `--to`**：按 `state.order` 切片（含两端）；`--from` 起点之前必须已有产物。`keep_going` 只影响「失败后是否继续下一阶段」，不影响闸门本身。

---

## 5. 溯源与可复现（`provenance.py`）

设计动机：`state.json` 本来不记参数；A2 只把 `geometry.in` 的 sha 绑进 `protocol.json`；阶段之间只查文件存在。于是「同一个 run 目录，换一份 `smj.yaml` 或换一个 species 目录，结果就不可解释」，而且没有任何一处会把上游产物与本次解析绑定。三件产物对症：

1. **`run_spec.json`（run 级）**：首次 `prepare` 时连同一份**完整解析后的配置**落盘——`schema: "smj.run_spec.v1"`、分子/电极库哈希、代码版本、软件路径与本地二进制 sha256。配置漂移默认拒绝；`--force` 重绑并留 `run_spec.previous.json`。远端阶段没有本地二进制，退化为记录解析到的命令与版本字符串。
2. **`protocol.json`（仅 SIESTA 阶段写，阶段级）**：`sha256(protocol)` —— 协议指纹只覆盖**改变物理的子集**（力阈值、泛函、展宽、窗口、自旋……），策略版本 `PROTOCOL_SCHEMA=3`。A 链没有逐阶段 `protocol.json`，只有 `run_spec` 里的 run 级 `protocol_sha256`。改注释/改路径不会让指纹漂。
3. **输入/输出哈希**：prepare 写 `inputs_sha256`、collect 写 `outputs_sha256`，两者都在 `state.json`（**没有 `inputs.json`/`outputs.json`**）；上限可配 `provenance.max_hash_bytes`（默认 128 MiB，最小 1 MiB）。**缺失/超限/不可读的输入**会记进 `inputs_hash_missing: [{name,size,reason}]`（reason=`missing|oversize|unreadable`），写入 state 并在报告 0. 概览与 `manifest.json` 的 provenance 里可见，不再静默跳过；输出侧超限/缺件照旧记进 `output_hash_missing`。外加 `verify_parent_geometry`：下游阶段拿上游 `geometry` 的 sha 与 metadata 比对，不一致直接拒。

「为什么是 prepare 时写一次」：`prepare` 是唯一一个既知道配置、又知道上游产物指纹的时刻；放到 `collect` 就来不及拦「配置在跑的过程中被改」。

配套：`software_observed.json`（仅**没有** `run_spec.json` 的 legacy run 才写，正常 run 的软件版本记在 `run_spec["software"]["observed"]`）、`saved_structures/`（输入与终态几何存档）、`review.json` 里的 `parent_fingerprint`。

---

## 6. 验收判据

### 6.1 状态与结构闸门（A 链）

**状态**：阶段必须 `collected`/`skipped` 才算完成；`submitted`/`waiting`/`finished` 视为未完成；`submit_unknown` 视为不可判定（人工介入）。

**建结结构**（`junction.validate`，`smj review` 与 `preflight` 共用）：

| 判据 | 级别 | 检查内容 |
|------|------|----------|
| `junction_geom_inputs` | error | 只查 `geometry.in` 存在；解析失败时异常直接抛给调用方（`validate_junction_geometry` 不把解析错误包成 check） |
| `junction_geom_metadata` | error | `electrode_metadata.json` 存在（缺失即无法校验表面索引） |
| `junction_geom_surface_valid` | error | 表面索引非空、不越界、左右不相交、表面原子与 `electrode.element` 同种 |
| `junction_geom_surface_side` | error | 每个表面索引落在输运轴的**正确一侧**（轴向优先取左右电极质心连线，缺电极索引时退回锚定原子连线）；两侧都无法定向时降为 warn |
| `junction_geom_contacts` | error | 无原子重叠：元素对距离 < 0.7 × 共价半径和即失败（只对 3.0 Å 内原子对判定） |
| `junction_geom_anchor_aus` | warn/info（按化学分流） | 硫醇盐 S–Au：2.40–2.44 Å 带内 ok、带外 warn；硫醚（–S–）/完整硫醇（–SH）：≤ 3.50 Å（vdW 和）为配位接触、ok，超过 warn；非 S 锚或非 Au 电极：只报距离、不套带；识别不出锚 → warn |
| `junction_geom_electrode_extent` | info | 电极沿输运轴左右延伸量（只报告；下限 N 无源待定） |
| `junction_connection_check` | error/warn | 由 `fingerprint.check_confirmation` 判：有记录且几何 **sha256** 严格相同 → ok；有记录但指纹不符 → error（须重新确认）；无记录 → warn。`connection_check_deviation`（0.15）**只用于** `smj review --accept-deviation` 的人工豁免分支，不参与这里的通判 |

**表面索引确定性 `det-v1`**（`junction/surface_index.pick_surface_triple`）：每侧选 3 个原子时，按「最长边 / 质心间距 / 面积」各以 `BUCKET_A = 0.05 Å` 分桶（1e-6 精度比较会让浮点噪声决定选哪个原子）再取字典序，同桶记 `tie_count`（`symmetric_tie`）。metadata 里 `surface_rule="det-v1"`；`smj review` 会**重算并与 metadata 对照**——det-v1 的 run 不一致即报错，早于 det-v1 的旧 run 只记录不判死。

### 6.2 物理判据（`junction/criteria.py`，24 条注册表）

注册表字段：`name`、`kind`（`physical`/`engineering`）、`gate`（`error` 硬闸门 / `warn` 软闸门）、`band`（期望区间）、`source`（DOI）、`note`、`applies_to`（族闸门）、`emitter`（谁发射：`run_criteria` / `validate` / `stage_collect` / `manual`）。**未登记判据按 `warn` 处理**（不放过，但也不硬杀）；`lint_registry` 强制 `emitter` 必填且取值合法。

**2026-12-12 类型校准**：3 条没有一手文献源的数值口径（`te_thermal_window_coverage` / `te_fermi_quadrature` / `k_e_zt_order`）由 `physical` 改为 `engineering`——它们约束的是窗口覆盖率、求积精度与量纲自洽，不是可引用的物理律；`KNOWN_GAPS` 随之清零。现 24 条 = **physical 11 + engineering 13**；物理归约（`physics_verdict`）与报告统计分别计数，不得混同。

**实际发射点（别把注册表当成 24 条都会出现）**：`run_criteria` 9 条由 `evaluate_run_criteria` 发射（`te_present` 仅缺件/不可解析、`te_window_covers_efermi`、`te_thermal_window_coverage`、`te_fermi_quadrature`、`t_ef_resonance_attribution`、`g_in_theory_band`、`seebeck_sign`、`k_e_zt_order`、`spin_channel_consistency`）；`validate` 13 条（`gaussian_no_imaginary` 由 `validate.py:199-202` 按虚频数、`scf_converged` 按 `aims.out` 的 SCF 失败标记显式发射、`au_s_bond` 在 `validate_junction_geometry` 里按 2.40–2.44 Å 带发射、声子 10 条由 `phonon/checks.py`）；`stage_collect` 1 条（`electrodes_disjoint` 由 `aitranss_te` prepare 的 `self_energy.py` 分区校验硬拒）；`manual` 1 条（`grid_independence`，需人工判读）。报告 0.1 节单列「需人工评估」「由阶段闸门把关（不产生 check 行）」与「本次未自动判定」，覆盖情况写进 `manifest.json` 的 `criteria_coverage`（含 `gate_checked`）。

**电子输运（14 条）**

| 判据 | 闸门 | 条件/带 | 依据 |
|------|------|---------|------|
| `gaussian_no_imaginary` | physical / error | 无虚频（−10 cm⁻¹ 低频阈值为工程容限，非文献带） | THY（Thygesen 2005，doi 10.1016/j.chemphys.2005.05.032） |
| `scf_converged` | eng / error | SCF 收敛 | — |
| `te_present` | eng / error | **只看 `TE.dat` 存在且可解析**（缺失/解析失败记 `missing`，归约 `inconclusive`；`te.out` 不参与本判据） | — |
| `grid_independence` | physical / warn | 抽稀后 L0/L1/L2 相对变化 ≤ 1%（实测 ≤0.09%） | THY（Thygesen 2005 §V.2 口径） |
| `electrodes_disjoint` | eng / error | 左右无交叉索引 | — |
| `au_s_bond` | physical / warn | 2.40–2.44 Å | Jackson 2009 |
| `t_ef_resonance_attribution` | physical / warn | 无峰 → pass；峰落在族预期侧且 \|ΔE\|∈[0.15, 1.0] eV → pass；侧别不符/距 E_F 过近/通道未知 → warn | THY §V.2；0.15 eV 下限取 PBE 能级误差量级（Gulyaev 2026） |
| `g_in_theory_band` | physical / warn | 0.03–0.4 G0 | 派生包络 |
| `seebeck_sign` | physical / error | 符号与 HOMO/LUMO 归因一致 | Reddy 2007 |
| `te_window_covers_efermi` | physical / error | 能量窗跨 E_F | — |
| `te_thermal_window_coverage` | eng / error | ≥ 0.95 | 热展宽覆盖（工程容限） |
| `te_fermi_quadrature` | eng / error | [0.95, 1.05]，一阶矩 ≤ 0.25 kBT | Fermi 窗口数值求积（工程容限） |
| `k_e_zt_order` | eng / warn | κe ≥ 0 且 ZT ≥ 0（量纲自洽） | 非负一致性约定，无一手实验源；2026-12-12 改归 engineering |
| `spin_channel_consistency` | eng / error | 两通道一致（开壳） | 自旋通道 |

**声子热导（10 条）**

| 判据 | 闸门 | 条件/带 | 依据 |
|------|------|---------|------|
| `ph_transmission_present` | eng / error | thermal.json 有 T_ph/G_ph | — |
| `ph_relax_converged` | eng / error | ≤ 1e-2 eV/Å | — |
| `ph_band_top_zero` | physical / error | 带顶 19.5 meV 以上 T ≤ 1e-6 | LYN（Lynn 1973：fcc-Au 最高支 4.71 THz） |
| `ph_quantum_bound` | physical / error | G_ph ≤ 3 G_Q | 量子极限 |
| `ph_acoustic_limit` | physical / error | T_ph(ω→0) ≤ 3 | 声学支 |
| `ph_asr_residual` | eng / warn | 三个刚性平移方向的相对残差 ≤ 1e-3（缺分区证据 → 未定） | ASR 残差 |
| `ph_fc_symmetry` | eng / warn | < 5% 不对称 | 力常数对称性 |
| `ph_imaginary_modes` | physical / warn | 无 < −10 cm⁻¹ 的虚频（−10 是数值噪声容限） | KLO（同族做法） |
| `ph_lead_cell_match` | eng / error | 电极力常数与器件胞匹配 | — |
| `ph_grid_independence` | eng / warn | < 5%（D14 由 1% 重标） | — |

**归约（`physics_verdict`，机械判据，不替代科学裁决）**

```
空 checks                     → inconclusive（reason = no_checks）
check.applicable=False        → 进 not_applicable_criteria，不参与闸门
check.physics=False           → 纯工程检查，不进科学归约
gate=error 未过 且 missing     → inconclusive（missing_evidence）
gate=error 未过 且无缺失      → failed（failed_criteria）
gate=warn 未过 / 未登记判据   → inconclusive
可判别闸门全 applicable=False → inconclusive（warns = ['no_applicable_gate']）
否则                          → passed
```

**判定优先级：先看 `errs`，非空即 `failed`；再看 `warns`/`unknown`/`missing`，非空即 `inconclusive`。**

`VERDICT_WORDING = {passed: 支持 H0, failed: 否证 H0, inconclusive: 无法判定}`；`ALLOWED_ACTION` 里 `passed` 才能进入发布/预测卡。开壳层出现 `no_applicable_gate` 时措辞追加「开壳层判据未校准；如需物理解读，需先用开壳层参考体系标定 `g_in_theory_band`/`seebeck_sign`」。

**共振归因（`EXPECTED_RESONANCE` 族表）**

| 族 | 期望共振位置 | 依据 |
|----|--------------|------|
| `Au-BDT-Au` | HOMO 侧（窄峰约 −1.0 eV） | Thygesen 2005；Reddy 2007（S = +8.7 ± 2.1 µV/K） |
| `Au-(4,4'-bipyridine)-Au` | LUMO 侧（LUMO 在 E_F 上方 1.47–1.53 eV） | Widawsky 2012（S = −9.5 µV/K） |
| `Au-(2,6-azulenedithiol)-Au` | HOMO 侧（GW 修正后） | Xia 2014 |
| `Au-alkane-dithiol-Au` | 无（β_N ≈ 1.0 ± 0.1；出现近 E_F 峰即 warn） | Xu & Tao 2003 |
| `Au-(1,4-diaminobenzene)-Au` | HOMO 侧（胺锚 Au–NH₂，hole 隧穿） | Venkataraman 2007（doi 10.1021/nl062923j）；Widawsky 2012 实验 S＞0 |
| 其它未登记 | 按实测 Seebeck 符号自洽归因 | — |

**共振语义**：`t_ef_resonance_attribution` 找的是 E_F **附近**的峰（`PEAK_SEARCH_WINDOW_EV = 1.0`、`PEAK_PROMINENCE = 0.1`、`significant_peaks`），族表只决定「这个峰应当属于 HOMO 侧还是 LUMO 侧」，是**归因**，不是新判据。

### 6.3 双轨判定（工程轨 / 科学轨）

| 轨 | 载体 | 取值 |
|----|------|------|
| 工程 | `verdict.py` | `passed` / `failed`（跑完没跑完）+ `run_incomplete` 合成判据（`first_incomplete` 指第一处未完成） |
| 科学 | `physics_verdict` | 只有 3 个值：`passed` / `failed` / `inconclusive`；`no_applicable_gate` 是 `inconclusive_criteria` 里的字符串标记，`applicable=False` 是**每条 check** 的字段 |

- **物理 `inconclusive` 不得包装成 `passed`**（AGENTS.md 口径）；报告里两者同时给。
- `judgment_fingerprint()` = sha256(相对 `smj/` 包根的路径 + 源码字节：`verdict.py`、`checks.py`、`siesta/report.py` 与 `junction/*.py` 整目录，带 `schema: "smj.judgment.v2"` 与文件名)，判据版本随结果落盘，改判据会让旧结果自动失去可比性（改 `landauer.py` 一个字节也算）。
- SIESTA 链另有 `siesta.report._physics_verdict`（§2.B8），只有 screening + kconv 两件证据，`passed` 的含义比 A 链窄得多。

---

## 7. 目录布局与产物

```
<run.dir>/<run.name>/                 # 例：./bdt-a2 或 ~/smj-runs/bdt-a2
├── state.json                        # 唯一的阶段台账：状态/results/inputs_sha256/outputs_sha256/collect_failed
├── run_spec.json                     # 首次 prepare 落盘（--force 重绑留 previous）
├── run_spec.previous.json
├── manifest.json                     # smj report 产物
├── report.md
├── review.json                       # A2 结构复核 / 连接核对（transiesta run 带 physics_verdict）
├── saved_structures/                 # 扁平命名 + manifest.json（只存输入与优化/弛豫终态）
│   ├── 0001_molecule_opt_input.xyz
│   ├── 0002_molecule_opt_optimized.xyz
│   ├── 0003_aims_tip_relax_molecule_tips.xyz
│   ├── 0004_electrode_build_junction.xyz
│   └── manifest.json
├── kconv.json                        # 仅有 smj siesta-kconv --json-out/--out 时才写
├── software_observed.json            # 仅「没有 run_spec.json」的 legacy run 才有
├── molecule_opt/                     # ── A 链 ──
│   ├── geometry.in control.in sub_aims.sh input_summary.json
│   ├── aims.out geometry.in.next_step opt.xyz species.json
│   └── gaussian/                     # 仅 opt_engine=gaussian 分支
├── aims_tip_relax/
│   ├── geometry.in control.in sub_aims.sh input_summary.json
│   ├── aims.out geometry.in.next_step opt_neutral.xyz review_tips.xyz
├── electrode_build/                  # 本地阶段，无 sub_aims.sh
│   ├── geometry.in electrode_metadata.json review_junction.xyz
│   └── connection_check.json connection_check_viz.png   # smj review 自动登记后
├── aims_scf/
│   ├── geometry.in control.in sub_aims.sh input_summary.json
│   ├── aims.out omat.aims mos.aims basis-indices.out
│   ├── spin_density.cube             # extra_outputs: spin_density
│   └── spin_partition.json           # 开壳 + hirshfeld 时
├── aitranss_te/
│   ├── tcontrol self.energy.in sub_te.sh input_summary.json
│   └── TE.dat te.out
├── junction_analyze/
│   └── results.json T_E.png T_E.pdf
├── molecule_opt/                     # ── B 链（同名阶段，SIESTA 版）──
│   ├── molecule.fdf geometry.json protocol.json input.sha256 output.sha256
│   ├── sub_siesta.sh siesta.out opt.xyz molecule.json
├── molecule_dscf/                    # 可选
│   ├── neutral.fdf cation.fdf anion.fdf dscf.json      # 三态 + 汇总
├── siesta_electrode/
│   ├── electrode.fdf geometry.json protocol.json input.sha256 output.sha256
│   ├── sub_siesta.sh siesta.out electrode.HSX electrode.TSDE electrode.json
├── siesta_junction_relax/
│   ├── device.fdf geometry.json protocol.json
│   ├── final_geometry.json contacts.json relax.json
├── transiesta_scf/
│   ├── transiesta.fdf geometry.json protocol.json
│   ├── device.TS.HSX device.TSDE scf.json
├── tbtrans_te/
│   ├── tbtrans.fdf tbtrans-input.json energies.dat
│   └── transmission.tsv spectrum.json tbtrans.out
├── junction_analyze/                 # B 链同名阶段（TBtrans 版，只出 png）
│   └── results.json T_E.png
├── thermal_device/                   # ── C 链 ──
│   └── geometry.in device_metadata.json
├── thermal_relax/
│   └── control.in sub_thermal_relax.sh aims.out geometry.in.next_step
├── thermal_fc/
│   ├── geometry.in control.in sub_thermal_fc.sh
│   ├── displacements.json force_constants.npy fc_summary.json forces_all.json
│   └── fc/NNNN/{geometry.in, control.in, aims.out, forces.json, .done}   # 每个数组任务一个槽位
└── thermal_analyze/
    ├── thermal.json environment.json [sensitivity.json]
    └── thermal_spectrum.png thermal_conductance_vs_temperature.png
```

- **一个 run 目录就是一个完整实验记录**：状态 + 配置快照 + 每个阶段的输入/输出/协议 + 判定 + 报告。拷贝这个目录即可复现分析（不需要原始 `smj.yaml` 也能解释结果）。
- `saved_structures/` **只存输入与优化/弛豫终态**：SCF 与 TE 的静态产物不入册；文件名是扁平的 `<序号>_<阶段>_<kind>.xyz`（FHI-aims 原生格式存 `.geometry.in`），序号只增不减，清单在 `manifest.json`。
- A/B 链阶段名有重叠（`molecule_opt`、`junction_analyze`），但**同一 run 目录只会是其中一条链的布局**（由 `transport.backend` 决定），不要手动混放。

---

## 8. 物理口径与单位

### 8.1 单位速查

| 量 | 内部单位 | 对外单位 | 备注 |
|----|----------|----------|------|
| 能量 | Ha（AITRANSS/`tcontrol`） / eV（分析、报告） | eV | `Ha→eV = 27.211386245988` |
| 长度 | Å | Å | 力 `eV/Å`；位移 Å |
| 电导 | G0 | G0（`G/G0`） | **G0 = 2e²/h（自旋简并口径）**，故 `G/G0 = ½∫(Tα+Tβ)·w dE`；闭壳层 T=1 时 `G/G0 = 1`。`log10_G_over_G0_like` 的 `_like` 就是提醒这里是项目近似 |
| Seebeck | — | µV/K | `S = −1e6·L1/(L0·T)` |
| 电子热导 | — | pW/K | `κ_e = 1.602e-7·(L2 − L1²/L0)·2/(h·T)` |
| 声子热导 | — | pW/K 或 G0 | `G_ph`；量子极限 `3 G_Q`（三个声学通道） |
| ZT | — | 无量纲 | `ZT_e` 只含电子项；`ZT_total` 只作报告、不 gate |
| 温度 | K | K | 电子温度 `transport.temperature`；热导 yaml 键是 `thermal.temperature`（`temperature_K` 只是数据类字段/结果键） |
| 磁矩 | μB | μB | `initial_moments` 1-based |

### 8.2 能量窗口径（最容易错的一条）

- **`transport.energy_window` 是 eV 相对费米能级**：`E − E_F ∈ [−2.0, +2.0] eV`，801 点，步长 0.005 eV。
- `aitranss_te` 在 prepare 时从 `aims_scf/aims.out` 读 efermi，换算成 `tcontrol` 需要的 Ha 绝对 `$ener/$estep/$eend`（`ener = efermi + ener_eV/27.211…`）。缺 efermi → `StageBlocked`，不猜。
- 旧口径 Ha 绝对三元组 `[-0.21, 0.0002, -0.17]` 仍可读（显式写入即按绝对解释）；`ener/estep/eend` 恒为 Ha 绝对覆盖。
- **TE.dat 两套列**：第 1 列 Ha 绝对、第 2 列 `E − E_F`（eV）。分析全程用第 2 列；混用是「Seebeck 符号反了」的常见根因。
- B 链窗口必须 eV 相对：`transport.ener/estep/eend` 在 transiesta 后端会被直接拒绝。

### 8.3 电极与晶格

fcc(111) 登记晶格常数（Å）：Au 4.07823、Ag 4.08530、Cu 3.61496、Ni 3.52360、Pt 3.92360、Pd 3.89070、Al 4.04950。

内置团簇几何（site-304 型，完整 60 原子/侧）：`Δz = a/√3 = 2.35455`、`Δy = Δz/√2 = 1.66492`、`Δx = Δz·√3/(2√2) = 1.44186`；56 个体原子 = 1+3+6+10+15+21 逐层叠加，再加 4 个额外原子凑满 60。默认 `au_per_electrode: 30` 会按整层截断到 **35 原子/侧**（配置上限也是 30），`null` 才取完整 60。库版默认是 `fcc111.au.clusters.37_atoms/...`（37 原子、`nlayers` 建议 3），与 builtin **不可跨源直接比 G**。

`element` 与 `a_lattice` 是**物理参数**：换 `element: Ag` 会自动按 Ag 晶格（4.08530）建簇；`a_lattice` 只在需要非默认值时写。

### 8.4 自旋

- 闭壳层：`T` 已含自旋简并，`G/G0 = ∫T·w dE`（即 `L0`）；`S` 取平均。
- 开壳层：单通道 `G/G0` 与 `S` 分开记（`spin` 段 + `Sα − Sβ`），`max_transmission` 取 `(α+β)/2`；`allow_single_channel: false` 时单通道数据**不允许**进入判定。
- 开壳层的族表判据未校准：`no_applicable_gate` 是正常结论，不是 bug。

---

## 9. 资源估算

`preflight` 与 `prepare` 用**同一个估算函数**（`resources.py`）：线性/幂律拟合各阶段历史耗时与内存，再加余量。这是「估算」，不是承诺。

| 阶段 | 墙钟 | 内存 | ntasks | 下限 | 余量 |
|------|------|------|--------|------|------|
| `molecule_opt`（Gaussian 口径） | 60 s + 10 s/atom | 4 GiB + 0.05 GiB/atom | 1 | 900 s | 墙钟 ×1.25 / 内存 ×1.20 |
| `aims_tip_relax`（aims 优化口径） | 180 s + 30 s/atom | 8 GiB + 0.10 GiB/atom | 4 | 900 s | 同上 |
| `au_relax`（legacy） | 300 s + 40 s/atom | 10 GiB + 0.10 GiB/atom | 4 | 1800 s | 同上 |
| `aims_scf` | 4320 s × (N/132)^3.0 | 13.3 GiB × (N/132)^2.0 | 4 | 1800 s | 同上 |
| `aitranss_te` | 2552 s × (N/132)^3.0 | 8.0 GiB × (N/132)^1.5 | 1（cpus 1） | 1800 s | 同上 |

- 锚点 N=132 来自 BDT 体系（135 原子按 132 插值）。
- 提交时 `--time = 预期 × 1.9`（Slurm 不奖励省时间，超时被杀最贵）；硬上限 **72 h / 128 GiB**，超过报 `resource_capped`（不是 warning，是 error）。
- `resource_budget` **不是**用户可配预算：它和 `resource_capped` 用的是同一组 72 h / 128 GiB 上限（`WALLTIME_CAP_S`、`MEM_CAP_GIB`），两者都是 error、都阻断提交。
- **B 链（SiESTA）/ C 链（热导）不在这张表里**：`estimate_smj_resources` 只给 A 链四个远端阶段定锚点，其余阶段返回 `unknown`。因此 B 链每次 prepare 的 `Prepared.resources` 是空的，`#SBATCH` 头直接取 `cluster.ntasks`（缺省 1 核）/ `cluster.time_limit` / `cluster.mem`——后两者为 `null` 时**整行省略**，没有 02:00:00/16G 回退；核数缺省时 B 链不按体系放大，要更多核就显式写 `cluster.ntasks`。`thermal_relax` 同理按 `cluster.ntasks` 与 `16G` 提交；`thermal_fc` 是数组作业，并发数 = `thermal.fc.array_parallel`（默认 8）、时长 = `thermal.fc.array_time_limit`、内存 = `thermal.fc.memory`，完全不走 `cluster` 段。
- **本地阶段**不占集群预算：`electrode_build` 在 preflight 里有显式「本地」分支（`resource_local`），`junction_analyze`/`thermal_device`/`thermal_analyze` 不在 `_RESOURCE_STAGES` 里、根本不进估算。
- `cluster.ntasks` 缺省时按阶段回退（A 链见上表）；`gres`/`account`/`qos` 可选，环境变量放 `cluster.env`。

---

## 10. 已知限制与常见坑

### 10.1 物理口径

1. **能量窗口是 eV 相对 E_F**：写成 Ha 绝对值会得到「窗口没覆盖 E_F」被 block（这是设计行为，别绕过）。
2. **`require_te_out: false` 要慎重**：它影响的是 `aitranss_te` 的验证性字段（`require_te_out`/`has_te_out`/`software` 解析），通道数本身由 `TE.dat` 的列数决定；放宽后少了交叉核对，出错时更难定位。
3. **`pin_contact: false`（默认）与库电极不可横比**：一个接触自由、一个固定搭在 37 原子库簇上，G 的差异里混着几何差异；`contact_pinned` 记在 results 里就是为了让你事后能拆开。
4. **7 点样本只验证管线**：`points ≤ 7` 时免责 note 会写进 results；这种结果不能进论文。
5. **`ZT_e` 只含电子项**：`k_e_zt_order` 是量级闸门；`ZT_total = ZT_e/(1+G_ph/k_e)` 只报告不 gate。
6. **不同 protocol 的 G 不可比**：电极源（builtin 60 vs library 37）、pin 状态、`a_lattice`、`strip_thiol_h` 任一不同，就属于不同方法（热导同理，D15）。
7. **共振归因不是拟合**：族表给的是「峰该在哪侧」，不是「峰必须在这个能量」；未登记族按 Seebeck 符号自洽归因，`no_applicable_gate` 是合法结论。

### 10.2 配置与执行

8. **`smj init` 的模板不含 `siesta:` 与 `thermal:`**：要跑 B/C 链必须手写这两段（0.4.0 的新能力）。`siesta` 段写错字段名会直接 `ConfigError`（不静默忽略）。
9. **`siesta` 段检查不通过时 backend 会落空**：写了 `siesta` 却把 backend 留成 `aitranss` 会报错；`dscf.enabled` 只在 transiesta 下才生成 `molecule_dscf`。
10. **`thermal.enabled: false` 时 `smj thermal` 直接拒绝**；`lead_fc: auto` 需要随包资产，资产缺失时由热导阶段自己报错（`smj verify` **不查**它）。
11. **TBtrans 需要 NetCDF-4**：`siesta/stages.py` 里写死 `module load siesta/5.4.2-gpu-netcdf`（常量 `MODULE`，不是配置项，也改不了）；二进制不支持 NetCDF-4 时 `preflight` 报 `siesta_binary_invalid`。
12. **`species_dir` 必须显式配置**：换机器/换集群目录通常不同；`paths.species_defaults` 只是回退。`cluster.env` 里 `g16root`/`g16_module`/`aims_bin`/`aims_ld_module`/`aitranss_bin`/`mkl_lib` 按需给。
13. **脚本里出现 `UNCONFIGURED` 会被 submit 拒绝**：这是有意留的「未配置占位」，不是漏改。
14. **`--wait` 超时不是失败**：状态留在 `waiting`，退出码 2；补 `--collect` 或再 `--wait` 都行。
15. **`submit_unknown` 不要手点重提**：先 `smj status` 确认作业是否真在跑（可能已提交但 SSH 断在回包）。`--force` 会解除**所有**状态检查（含 `submit_unknown`/`submitted`），所以确实要重投时才用它。
16. **连接核对默认自动登记**（`auto_connection_check: true`）：想要人工卡点，把它设 false 再 `smj review --approve`；`review.json` 里 `who` 字段记录谁签的。
17. **重跑会覆盖图**：`smj review --png`（缺省 `connection_check_viz.png`）与 `junction_analyze` 的 `T_E.png`/`T_E.pdf` 同名重跑直接覆盖，旧图不备份。
18. **dry-run 会在缺上游产物处停**：`--dry-run` 只代表「不提交」，不代表「不需要上游」。

### 10.3 阶段与判定

19. **`gaussian_no_imaginary` 只在有虚频数据时发射**：它由 `validate.py` 从阶段结果里读虚频数；aims 分支默认不跑振动分析，所以通常不出现，aims 侧靠 `molecule_opt` 的几何合理性检查兜底。
20. **`au_relax` 不在主链**：它只在历史 run 或显式 `smj stage au_relax` 时可用；`electrode.relax: true` 只影响它。
21. **`KS_method serial` 不能改**：并行 KS 会让 `omat.aims`/`mos.aims` 的格式不可复现，`aitranss_te` 可能读到错位数据。
22. **`au_per_electrode` 只对 builtin 生效**：library 模式下忽略；想在库上「加原子」得换 `library_cluster`。
23. **锚定原子不限于 S**：`left_anchor`/`right_anchor` 也能写 N/O/P 等元素名，但去掉 S–H 的逻辑只对 S 自动生效；`strip_thiol_h: true` 对 -NH2 强制要求恰好 1 个 H，否则 fail-closed（故意的，不猜构型）。
24. **开壳层判定普遍 `no_applicable_gate`**：族表是按闭壳层证据校准的，开壳层要先自标定 §6.2 里那两条判据，否则只能给 inconclusive。
25. **B 链 `passed` 的含义很窄**：只覆盖屏蔽判据 + 横向 k 点；ΔSCF 偏差、接触计划、光谱细节都不在里面。
26. **`junction_analyze` 的绘图失败只记 note**：matplotlib 属可选依赖（`[plot]`/`[siesta]`/`[all]` extra），没装时 `results.json` 照样出，只是没有 `T_E.png`/`T_E.pdf`。
27. **`smj run` 不自动跑 preflight / review / report**：三条链都是。忘了 review 就等于没有结构闸门记录。

---

## 附：命令速查

| 目的 | 命令 |
|------|------|
| 初始化配置 | `smj init <dir> --xyz molecule.xyz` |
| 看阶段与下一步 | `smj plan` |
| 预检 | `smj preflight --stage aims_scf` |
| 全链跑 A 链 | `smj run --from molecule_opt --to junction_analyze` |
| 全链跑 B 链 | 改 `transport.backend: transiesta` 后同样命令 |
| 只生成输入 | `smj run --to molecule_opt --prepare` / `smj stage aims_scf --prepare` |
| 出报告 | `smj report`；`--json` 给上层脚本；`--strict` 做 CI 门槛 |
| 跑单阶段 | `smj stage aims_tip_relax --run` |
| 结构复核 | `smj review [--png ...]`；签收 `smj review --approve --who <名字>` |
| 关连接核对 | `smj review --no-connection-check` |
| 看状态 | `smj status`（可选阶段名） |
| 独立复核分析 | `smj analyze [--force] [--plot out.png]`（run 目录取自配置） |
| 出图 | `smj plot <run 1> [<run 2> ...]`（多输入叠加，`--layout panels`） |
| PDOS | `smj pdos <run 目录>` |
| 自旋汇总 | `smj spin <run 目录>` |
| 本地一致性 | `smj audit`（run 目录取自配置）；安装自检 `smj verify` |
| 构象分支 | `smj ensemble --smiles "<SMILES>" --n 20 --keep 3 --report` |
| 化学态对照 | `smj variants --xyz FILE --kind both` |
| species 审计 | `smj species [--dir DIR] --json` |
| 接触计划 | `smj contacts plan --motif flat --height 2.3 --site fcc` |
| 接触对照 | `smj contacts compare <scan.json 或 run 目录>` |
| k 点收敛 | `smj siesta-kconv <base> <refined>` |
| 热导链 | `smj thermal --run`；单阶段 `smj thermal --stage thermal_fc --run` |
| 只重算热导 | `smj thermal --analyze-only` |
| 补跑力常数槽位 | `smj thermal --retry 17,203` / `--retry not-converged` |
| η/步长敏感性 | `smj thermal --sensitivity` |
| 热导跨 run 比 | `smj thermal-compare <dir> <dir>... [--strict]` |
| 电极力常数资产 | `smj lead-fc --show` / `--export DIR` |

---

## 文档维护与代码同步点

改动以下位置时，本文件必须同步：

- `src/smj/state.py` 的 `STAGE_ORDER` / `SIESTA_STAGE_ORDER` / `THERMAL_STAGE_ORDER` / `OPTIONAL_STAGES` / `STATUSES` → §0、§1.1–1.3、§4.2；
- `src/smj/config.py` 的 dataclass 默认值 → §2、§3；
- `src/smj/junction/criteria.py` 的 `CRITERIA` 注册表 / `EXPECTED_RESONANCE` → §6.2；
- `src/smj/report.py` 的 `render_report` 章节 → §2.A7；
- `src/smj/resources.py` 的模型系数 → §9。

数值基线：改动 `src/smj/junction/` 后跑 `python scripts/gen_junction_provenance.py` 刷新 `PROVENANCE.json`，并 `python scripts/gen_demo_reference.py --check` 确认 demo 基线没漂。

参考表同步：改动上面的 CLI 解析器 / dataclass 默认值 / 阶段注册表 / 判据注册表后，跑 `python scripts/gen_docs.py` 重新生成 `docs/reference.md`（CI 的 `docs` job 会拦忘记的情况），`tests/test_contracts.py` 会锁住子命令、阶段序、状态、退出码与判据结构。




