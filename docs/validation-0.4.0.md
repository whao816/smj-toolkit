# 0.4.0 验证记录（进行中）

记录 0.4.0 两个新功能（`smj contacts`、可选阶段 `molecule_dscf`）在真实集群上的
首次端到端证据。本文件随验证进展更新；0.4.0 未发布前不代表最终结论。

## 环境

- 集群：gpu1（`ssh gpu-outside`，Slurm，分区 `main`）
- 模块：`siesta/5.4.2-gpu-netcdf`（SIESTA 5.4.2、TranSIESTA、TBtrans）
- 赝势：PseudoDojo `nc-sr-04_pbe_standard_psml`（`runs/siesta-flat-pair/pseudos/`）
- 基组/XCF：DZP / PBE；MeshCutoff 300 Ry；电子温度 0.025 eV

## ΔSCF：H₂O₂ 气相探针（2026-11-29）

目的：验证可选阶段 `molecule_dscf` 在真实 SIESTA 5.4.2 上能 prepare→submit→collect，
并确认总能解析器与日志格式假设。**这是工具验证，不是 H₂O₂ 的物理常数测量。**

配置（`runs/dscf-probe/`，gitignored）：H₂O₂（4 原子，两 O 满足左右锚点），
`siesta.dscf {enabled: true, cation_multiplicity: 2, anion_multiplicity: 2}`，
立方超胞 22.075 Å。

| 阶段 | 作业 | 墙钟 | 结果 |
|---|---|---|---|
| `molecule_opt` | 26977 | — | collected |
| `molecule_dscf` | 26978 | 42.6 s | collected |

三态单点（同一几何、同一超胞、`MD.Steps 0`）：

| 态 | 电荷 | 多重度 | 总能 (eV) | SCF 迭代 | 末次自旋矩 (μB) |
|---|---:|---:|---:|---:|---:|
| neutral | 0 | 1 | −927.0219 | 16 | 0 |
| cation | +1 | 2 | −916.9648 | 17 | 1 |
| anion | −1 | 2 | −923.3242 | 20 | 1 |

`IP = E(cat) − E(neu) = 10.0571 eV`；`EA = E(neu) − E(an) = −3.6977 eV`；
`U = IP − EA = 13.7548 eV`。三份日志都按 `siesta: E_KS(eV) = …` 格式解析成功；
带电两份日志各有 `siesta: Emadel  = 0.925392`（eV）。

### 真实日志的格式事实（已写进代码）

1. **SIESTA 已经把 Madelung 项加进总能。** 核实 5.4.2 源码：`Src/madelung.f`
   计算 `Emad = q²·α/(2L)`（Ry，立方胞 α=5.6745947，BCC 7.278473、
   FCC 9.1697536），`Src/m_energies.F90` 把 `Emad` 加进 `Etot`。因此日志里的
   `siesta: Etot`/`E_KS(eV)` 已经是修正后的值；`IP/EA` 直接相减即可。
   此前把 `madelung:` 行当作修正值来源、再「减去它」的写法把口径弄反了，
   结果中的 `*_uncorrected_*` 才是「减去 Emadel 的周期值」（诊断用）。
2. **`madelung:` 行只有标记、没有数值。** 数值在 `siesta: Emadel`（eV，
   能量分解会打印两次，取最后一次）和 `OUTVARS.yml` 的 `Emadel:`（Ry）里。
   `dscf.json` 记 `states.*.madelung_eV` 与 `madelung_source`（`log`/`outvars`/
   `analytic-sc`）；解析式为兜底，复算时会在 `warnings` 里注明。
3. **日志同时出现 `siesta: Etot = …`（无单位）与 `siesta: E_KS(eV) = …`。**
   解析器按「最后一条匹配 + 优先级 E_KS > Etot(Ry) > Total(eV)」取到的是
   `E_KS(eV)`；实测三态都走这一条。
4. **EA 为负是基组问题，不是 Madelung。** 修正后 EA 仍为 −3.6977 eV：DZP 没有
   弥散函数，阴离子在气相不束缚。工具把这一条写进 `warnings`，report 用引用块显示；
   要报 EA 需扩基（如加弥散函数）并复核阴离子收敛态。

### 期间修复的真实 bug

- `state.json` 之前不落盘 `extra`，`sync_optional()` 写的可选阶段标记重载即丢，
  `state.order` 少一个阶段 → 现在非空 `extra` 随 state 保存，旧文件兼容。
- `smj report` / `smj review` 在标记缺失时不认识已采集的 `molecule_dscf`
  （manifest 的 `dscf` 恒为 `null`）→ 现在按「已采集记录」重新发现。
- 旧实现把 `madelung:` 行当修正值、再对已修正的总能减一次 → 口径反转；
  已按源码核实改成「总能已含修正、`*_uncorrected_*` 为诊断口径」。
- collect 在修正值不可用时曾打印 `IP=nan` → 改为明确备注未修正口径是否可用。

## 接触构型矩阵：bpy flat vs adatom（flat 完成，adatom 中止）

目的：`smj contacts plan` 产出的变体在真实链条上跑通，`smj contacts compare`
能在两个 motif 的实测接触状态下给出可复核的对照表。

计划（`runs/contacts-probe/scan/`，gitignored）：

| 变体 | motif | site | height (Å) |
|---|---|---|---:|
| `bpy-contacts-v001-ae43329c8d35` | flat | top | 2.35 |
| `bpy-contacts-v002-a2a7ac9b1bf3` | adatom | apex | 2.35 |

共同设置：Au(111) 3×3、6 principal layers、`slab_layers 8`、`movable_layers 1`；
k 网格 3×3×12（电极）/ 3×3×1（器件 SCF）/ 3×3×1（TBtrans）；两条链并行提交。

flat（v001）阶段墙钟与接触状态：

| 阶段 | 作业 | 墙钟 | 结果 |
|---|---|---:|---|
| molecule_opt | 26979 | 21 min | 20 原子，立方胞 27.108 Å |
| siesta_electrode | 26981 | 6 min | Au(111) 3×3、6 principal layers，HSX `b7fb4142…` |
| siesta_junction_relax | 26983 | 7 h 52 min（78 步） | max force 0.015574 eV/Å，SCF 11 次收敛 |
| transiesta_scf | 26985 | 1 h 06 min | 开边界 SCF collected |
| tbtrans_te | 26986 | 5 h 16 min | `>> End of run 30-NOV-2026 15:02:16` |

最终结果（`junction_analyze/results.json`，T = 300 K，unpolarized）：

| 量 | 值 |
|---|---:|
| G/G₀ | 1.8142033765e-3 |
| G | 1.4056614e-7 S |
| E_F | 0.19814 eV |
| 物理判定 | inconclusive（SIESTA 链不产出 ZT/热导，判据族未覆盖） |

弛豫后 `inspect_device`：左右均 flat/top、coordination 1、锚点–表面距离 2.35028 Å，
`migrated=false`（无位点迁移）。协议指纹 `ea045da79170`（自旋/展宽/TBtrans k 网格/
上游 sha256 相同）。该 G/G₀ 与 0.3.0 的 bpy flat 3×3 值 1.814203377e-3 在实际精度内
一致——同协议同收敛几何的复现性数据点，不是同一批产物。

首次回取因远端最后一行 `output.sha256` 与 `.dsh_done` 同秒写入而触发「回取缺件」，
重跑 `--collect` 即通过（亚秒竞态，非产物缺失）。

adatom（v002）中止，原因如实记录：第 114 个 geom step（14 h 14 min）时
max force 仍在 **0.47 ↔ 0.15 eV/Å** 间反复振荡（第 50 步曾到 0.098），判据 0.02
看不到收敛趋势；按 6.9 min/step 推算 200 步需约 23 h，超过该作业 `TimeLimit 20:00:00`
（无权限 `scontrol update` 延长），到时会被 Slurm 杀掉且 `read_relax` 会拒绝未收敛结果。
用户决定停止 v002、本轮只报 flat。`siesta_junction_relax` 状态留在 `finished`
（无采集产物），后续阶段未提交——这是未收敛、不是工具错误。被取消时最后一步的
几何（第 126 步）已导出为 `runs/contacts-probe/bpy-contacts-v002-junction-last.{xyz,vasp}`，
特征：adatom 在面内已偏离 atop 约 1.6 Å（滑向 hollow）、N–adatom 2.267/2.271 Å，
说明该接触在弛豫中发生了位点迁移。

`smj contacts compare` 实际输出（`runs/contacts-probe/scan/scan.json`）：

- 协议：1 个 run 有协议信息（digest `ea045da79170`），另 1 个尚未采集电导；
  adatom 行显示 `partial`，G/G0 与 E_F 为 `—`，不参与分组统计。
- 分组：`flat` 1 个 run，中位数 = 最小 = 最大 = 1.8142033765e-3。
- 工具按设计**不判最优接触、不改 physics_verdict**；因此本轮对照结论只覆盖 flat。

期间修复的真实 bug：
1. `smj contacts plan` 只改 motif/height，把基线配置里遗留的 `contact.site: top`
   带进 adatom 变体，`_contact` 正确拒绝（`adatom contact requires local site apex`）。
   已在 `src/smj/siesta/contacts.py` 增加 `_normalize_sites`（按 motif 归一化到
   apex/center，flat 非法位点回落 top），并补回归用例（提交 `16d0b2b`）。
2. 未采集电导的 run 被误标成 `protocol-differs`（没有协议信息 ≠ 协议不一致），
   已改为只有存在协议且与多数摘要不同才标记，协议摘要也区分「有几个 run 有协议信息」。

注：曾尝试复用 `runs/siesta-flat-pair/bpy-siesta-flat/siesta_electrode`，但该电极的
`electrode.fdf` 早于 `WriteMullikenPop 1`（0.3.0 加的体相 Mulliken 参考），
摘要不一致被 `electrode_reuse` 正确拒绝；本轮改为每个变体各建电极。

## 测试基线

- 全量：`1077 passed, 10 failed, 2 deselected, 26 errors`（本机 Windows/DSH 沙箱）；
  10 failed 与 26 errors 与 0.3.0 基线完全相同，均为环境限制（bash/Git Bash、
  `tmp_path` 落在沙箱只读区），新增 11 例 contacts + 19 例 dscf 全过。
- CI（Linux）以 `docs/validation-0.3.0.md` 记录的 1067 passed 基线为参照，
  0.4.0 发布前需在 CI 上重跑。
