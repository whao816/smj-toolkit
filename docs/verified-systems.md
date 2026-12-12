# 已验证体系一览

本页汇总**跑通过真实计算的体系与关键数值**，供跨版本对照与选参参考。各版本的完整记录见
[validation-0.2.0](validation-0.2.0.md)、[validation-0.3.0](validation-0.3.0.md)；工程判定
与物理判定的语义见 `README.md` §9.1。

## 0.2.0 电子链（FHI-aims + aitranss，Slurm 集群）

三套真实体系跑通全链，数值与耗时见 [`docs/validation-0.2.0.md`](validation-0.2.0.md)：

| 体系 | 锚定化学 | 结原子数 | 每侧 Au | G/G0 (L0) | 物理判定 |
|---|---|---|---|---|---|
| 1,4-benzenedithiol (BDT) | 硫醇盐 | 86 | 37 | 0.279 | passed（HOMO 峰 −0.34 eV 已归因） |
| azulene-2,6-dithiol (AZ) | 硫醇盐 | 92 | 37 | 0.381 | passed（HOMO 峰 −0.18 eV 已归因） |
| 2CN-656-4-thiomethylphenyl | 硫醚 | 128 | 37 | 0.00132 | passed（LUMO 峰 +0.24 eV 自洽归因） |

三套的工程判定均通过（SCF 收敛、TE 数据完整、阶段哈希闭环、连接核对有效）。2026-11-15 起，
E_F±1.0 eV 内的透射峰不再直接判 `inconclusive`，而是按族预期通道归因
（`t_ef_resonance_attribution`）；BDT 族判据只对标定族生效，AZ/2CN 不做该族比对。

## 0.3.0 SIESTA/TranSIESTA 零偏压路线（2026-11-27/28，gpu1）

同样平坦 Au(111) 接触下贯通六阶段，工程判定都通过，物理判定仍是 `inconclusive`；横向 k
收敛只在 ppd 上成立，详见 [`docs/validation-0.3.0.md`](validation-0.3.0.md)：

| 体系 | 锚定 | 横向 k（G/G0） | 判定 |
|---|---|---|---|
| bipyridine (bpy) | N / N | 3×3 1.814e-3 → 5×5 2.229e-3 → 7×7* 2.355e-3 | 工程 passed；数值 **failed**（+22.9%/+5.6%）；物理 inconclusive |
| p-phenylenediamine (ppd) | N / N | 3×3 0.4440 → 5×5 0.4408 | 工程 passed；数值 passed（−0.73%）；物理 inconclusive |

`*` 7×7 复用 5×5 的器件 SCF、只跑 TBtrans。5×5 的 Mulliken 屏蔽通过（最外两层 |Δq|<10⁻³ e）。
SIESTA 侧 FDF 未启用色散，接触几何不能与 AIMS 的 TS-vdW 口径直接互比；bpy 的 3×3/5×5
只能视为未收敛。

## 有限簇 vs 半无限（P1-1，2026-12-12）

同一 bpy 几何（`molecule.xyz` sha256 `b439a716…`）在两条电极表示下的 E_F 处
G/G0（= T(E_F)），由 `smj electrode-compare` 只读生成：

| 量 | 有限簇（AIMS，37 Au/侧） | 半无限（TranSIESTA，5×5，6 principal/8 slab） | 半无限/有限簇 |
|---|---:|---:|---:|
| G/G0 | 0.00115916 | 0.0022288 | 1.923×（+0.284 dex） |
| 物理判定 | —（旧 run 无 verdict） | inconclusive | — |

口径：能量窗（AIMS `[-0.21, 0.0002, -0.17]` Hartree vs TranSIESTA `[-1, 0.005, 1]` eV）、
接触几何记录、泛函/基组字段两侧不齐，且电极表示本身不同。工具因此把结论固定为
**仅定性**：这个比值只能回答“半无限化是否改变数量级”，不能当作实验对照，也不改变
任何 run 的判定。`runs/` 不入库，复现需各自本地 run 目录。

## 验证边界（0.4.3 / 0.5.0-dev）

| 能力 | 已验证到什么程度 | 明确未验证 / 不可外推 |
|---|---|---|
| AIMS 电子输运（G、S、k_e、ZT） | BDT/AZ/2CN 三套全链 + 判据；G 与实验差 14–25×，归因指向接触耦合/共振权重而非 E_F 对齐 | 单接触几何；37 Au/侧团簇；kT 仅电子项；开壳层 SOC/Kondo 未校准 |
| TranSIESTA 零偏压 G | bpy、ppd 两套 5×5 数值可重复；ppd 的 3×3→5×5 相对变化 −0.73% | bpy 横向 k 未收敛（+22.9%/+5.6%）；FDF 未启用色散；接触仅 flat；物理判定全部 inconclusive |
| 横向 k 收敛 | 只对 ppd 成立（容差 1%） | 不能外推到 bpy 或其它电极尺寸/元素 |
| 热导（声子） | AIMS 路线有 thermal 阶段与判据；ZT 的电子项与 G_ph 分属不同器件口径 | TranSIESTA 路线没有热导阶段；`thermal.zt.available=false` 时不得报总 ZT |
| 不确定度 §0.3 | AIMS 与 TranSIESTA 报告都已接线；缺 `uncertainty.json` 时显式写“未做预算” | 现有验证 run 都没有 uncertainty.json；A 类的 `k_points`、SIESTA 的 `siesta_quadrature` 仍是 not_assessed |
| 判据“无源缺口” | 2026-12-12 起清零：三条数值约定（`te_thermal_window_coverage`、`te_fermi_quadrature`、`k_e_zt_order`）改归 engineering | 它们不再计入 physical 失败；未来找到一手 DOI 才可重新升为 physical |

**总口径**：本仓所有 `passed` 都是“协议内机械判据通过”，不是实验有效性证据；
`inconclusive` 不得包装成 `passed`。未验证的边界必须在报告与论文里同时出现。
