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

`IP_raw = E(cat) − E(neu) = 10.0571 eV`；`EA_raw = E(neu) − E(an) = −3.6977 eV`；
`U_raw = IP − EA = 13.7548 eV`。三份日志都按 `siesta: E_KS(eV) = …` 格式解析成功。

### 真实日志的格式事实（已写进代码）

1. **`madelung:` 行只有标记、没有数值。** 带电两份日志各只有一行
   `madelung: Charged system with SC cell`，不给出修正能量。因此 corrected
   IP/EA/U 在该版本上无法计算：`dscf.json` 记 `madelung_value_missing: true`，
   `ip_eV/ea_eV/u_eV` 为 `null`，只保留 raw 值并在 report 中明确说明理由。
2. **日志同时出现 `siesta: Etot = …`（无单位）与 `siesta: E_KS(eV) = …`。**
   解析器按「最后一条匹配 + 优先级 E_KS > Etot(Ry) > Total(eV)」取到的是
   `E_KS(eV)`；实测三态都走这一条。
3. **raw EA 为负**是 22 Å 超胞里周期镜像净电荷的静电项所致（量级数 eV），
   不是物理电子亲和；报告与 `dscf.json` 都带 `scope` 说明「气相垂直、非器件充电能」。

### 期间修复的真实 bug

- `state.json` 之前不落盘 `extra`，`sync_optional()` 写的可选阶段标记重载即丢，
  `state.order` 少一个阶段 → 现在非空 `extra` 随 state 保存，旧文件兼容。
- `smj report` / `smj review` 在标记缺失时不认识已采集的 `molecule_dscf`
  （manifest 的 `dscf` 恒为 `null`）→ 现在按「已采集记录」重新发现。
- collect 在 corrected 值不可用时曾打印 `IP=nan` → 改为原始值 + 缺失说明。

## 接触构型矩阵：bpy flat vs adatom（进行中）

目的：`smj contacts plan` 产出的变体在真实链条上跑通，`smj contacts compare`
能在两个 motif 的实测接触状态下给出可复核的对照表。

计划（`runs/contacts-probe/scan/`，gitignored）：

| 变体 | motif | site | height (Å) |
|---|---|---|---:|
| `bpy-contacts-v001-ae43329c8d35` | flat | top | 2.35 |
| `bpy-contacts-v002-a2a7ac9b1bf3` | adatom | (apex) | 2.35 |

共同设置：Au(111) 3×3、6 principal layers、`slab_layers 8`、`movable_layers 1`；
k 网格 3×3×12（电极）/ 3×3×1（器件 SCF）/ 5×5×1（TBtrans）；两条链并行提交。

状态：**运行中**（2026-11-29 16:52 提交，molecule_opt 作业 26979 / 26980）。
预计每条约 17–18 h（结弛豫 ~8 h + TranSIESTA SCF ~1.7 h + TBtrans ~8 h）。
完成后在本节补：各阶段墙钟、intended/achieved 接触（final_site、migrated）、
G/G0 与 E_F、协议指纹是否一致，以及 `smj contacts compare` 的实际输出。

注：曾尝试复用 `runs/siesta-flat-pair/bpy-siesta-flat/siesta_electrode`，但该电极的
`electrode.fdf` 早于 `WriteMullikenPop 1`（0.3.0 加的体相 Mulliken 参考），
摘要不一致被 `electrode_reuse` 正确拒绝；本轮改为每个变体各建电极。

## 测试基线

- 全量：`1077 passed, 10 failed, 2 deselected, 26 errors`（本机 Windows/DSH 沙箱）；
  10 failed 与 26 errors 与 0.3.0 基线完全相同，均为环境限制（bash/Git Bash、
  `tmp_path` 落在沙箱只读区），新增 11 例 contacts + 19 例 dscf 全过。
- CI（Linux）以 `docs/validation-0.3.0.md` 记录的 1067 passed 基线为参照，
  0.4.0 发布前需在 CI 上重跑。
