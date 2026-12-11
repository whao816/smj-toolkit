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
