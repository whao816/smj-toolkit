# 声子热导：扫参、跨 run 比较与审计

本页是 `smj thermal` 的运维细则（README §10 只保留主链说明）：扫参、跨 run 比较、数组作业
补槽、环境/收敛证据与旧版本审计记录。

## 扫参（η × 步长）

`smj thermal --sensitivity -c smj.yaml` 复用已有 `force_constants.npy` 扫描 η×步长，写
`sensitivity.json`，并给 η→0 外推（只用生产步长下最小的两个 η 做渐近线性外推——`G(η)` 是
饱和的，全局拟合会被低端陡坡拖出比最小 η 还小的值）。生产配置 η=0.05/步长 0.05 时
G_ph≈13.72，步长引起的相对变化最大 2.46%（梯形积分底噪）。

## 跨 run 比较

`smj thermal-compare runs/` 先比协议再比数（温度、η、实际能量步长、`band_top_meV`、
`lead_fc_sha256`、右电极坐标变换），任一不一致在表前点名；`--strict` 遇到协议不一致直接返回
非零。跨协议的 `G_ph` 互比等于换方法（D15）。

## 数组作业掉点

`smj thermal --stage thermal_fc --retry missing`（或 `--retry 17,203`）复用已 prepare 脚本、
只换 `--array=` 槽位；`fc_summary.json` 里若 SCF 未收敛会直接报错。

## 环境与收敛

`thermal_analyze` 另写 `environment.json`（版本、numpy、aims 二进制 sha256、species 摘要、
lead FC sha256；`identity()` 不含路径）与 `thermal.json.convergence`（力常数截断/铅层数/器件区
三条轴）。`thermal-compare` 单列「环境不一致」与「协议不一致」。

## 历史审计（`cb65abf` 版本，仅描述该旧版本）

- 截断 4/5/6/7/8/10/12 Å → 14.36/15.29/15.48/15.48/15.93/15.93/15.93 pW/K（散布 9.8%）；
  6 层周期胞是 A–B–C–A–B–C 堆垛，参考层 1 不能由层 0 平移拼出（「两层主层 11.12 / 三层
  11.38」已撤回）。
- 旧非对称矩阵交换左右电极后 300 K 热导 15.107394 → 16.106344；改用互易矩阵与相邻主层后
  两种方向均为 **15.194481 pW/K**（ASR 残差：完整器件行 2.15×10⁻¹³，实际输运分区
  0.182 eV/Å²，相对 0.00277，门限 0.001）。另有 2 个虚频模低于 −10 cm⁻¹，本例复核为
  `inconclusive`。
- A/B 两套位移结果可用 `python scripts/gen_au_lead_fc.py --assemble runs/lead-fc
  runs/lead-fc-layer1 --out lead-ab` 生成独立资产；原始审计见
  [lead-mapping-audit](lead-mapping-audit-2026-11-25.md)。
