# smj-toolkit 0.4.0 发布说明

> GitHub Release 正文草稿：标题 `smj-toolkit 0.4.0`，Tag `v0.4.0`。
> 附件为 `dist/` 下的 wheel 与 sdist（文件名见文末）。
> 本文件随 sdist 分发，因此不写入自身构建产物的 sha256——哈希由发布者在构建后核对。

## 亮点

- **`smj contacts`：接触构型矩阵**（SIESTA-only）。`contacts plan --motif flat,adatom
  --height 2.35` 把 motif × height（flat 再加 site）展开成互相独立的变体配置，
  只写计划、不提交作业；执行仍复用 `scripts/scan_convergence.py run --yes`。
  `contacts compare` 读各 run 的 intended/achieved 接触状态、`G/G0`、`E_F` 与协议
  指纹：位点迁移（`migrated`）与协议不一致都会显式标注且不参与分组，
  **不给「最优接触」结论，也不改 `physics_verdict`**。
  非 flat motif 的 `site` 由几何固定（adatom/pyramid→apex、trimer→center），
  plan 阶段自动归一化，不会把基线配置里遗留的 `site: top` 带进 adatom 变体。
- **可选阶段 `molecule_dscf`：气相垂直 ΔSCF IP/EA**（SIESTA-only）。打开
  `siesta.dscf.enabled: true` 后，在 `molecule_opt` 与 `siesta_electrode` 之间插入
  同几何、同一立方超胞、同一基组/网格/XCF 的中性/阳离子/阴离子三个单点，
  输出 `IP = E(cat) − E(neu)`、`EA = E(neu) − E(an)`、`U = IP − EA`。
  默认关闭，关闭时链路与 0.3.0 完全一致；`smj stage molecule_dscf --run` 可单独跑。
- **Madelung 口径按源码核实**：SIESTA 5.4.2 的 `Src/madelung.f` 计算
  `Emad = q²·α/(2L)`，`m_energies.F90` 把它加进 `Etot`——日志里的总能**已含**
  Makov–Payne 领头项。`ip/ea/u` 直接由这套总能相减，`*_uncorrected_*` 是
  「总能 − Emadel」的诊断口径；`Emadel` 依次取自 `siesta: Emadel` 日志行、
  `OUTVARS.yml`（Ry→eV）或立方胞解析式，来源记进 `madelung_source`。
- **实测评暴露并修掉的三处问题**：`smj contacts plan` 的非 flat 位点归一化；
  未采集电导的 run 被误标 `protocol-differs`；`state.json` 原子替换在 Windows 上
  遇到短暂占用时重试（此前会中断整条链）。

## 验证

- 本机 Windows（DSH 沙箱）全量测试 **1083 passed, 2 deselected**，另有 10 个既有失败
  与 26 个 `tmp_path` 权限错误——全部与基线逐条相同，属环境限制；Linux CI 矩阵
  跑同一套测试并做 wheel/sdist 安装冒烟。
- **ΔSCF 探针**（H₂O₂，22.075 Å 胞，作业 26978，42.6 s）：三态 16/17/20 次 SCF 迭代，
  `IP=10.0571 eV`、`EA=−3.6977 eV`、`U=13.7548 eV`，`Emadel=0.925392 eV` 取自日志；
  未修正口径 IP=9.1317、EA=−2.7723 eV。EA 为负是 DZP 缺弥散函数的基组问题，
  工具已写入 `warnings`。
- **接触矩阵**（Au(111) 3×3、`slab_layers 8`、flat/top 2.35 Å，作业 26983/26985/26986）：
  弛豫后 `migrated=false`，`G/G0=1.8142033765e-3`、`G=1.4056614e-7 S`、`E_F=0.19814 eV`，
  与 0.3.0 同协议值 `1.814203377e-3` 一致；`smj contacts compare` 给出协议指纹
  `ea045da79170` 并正确把 adatom 行标为 `partial`。
- adatom 变体在 20 h 限额内未收敛（第 126 步 max force 仍在 0.47↔0.15 eV/Å 振荡），
  用户决定中止，状态保留为 `finished`（未采集）；导出几何显示 adatom 已面内偏移
  约 1.6 Å（atop→hollow），说明该接触在弛豫中发生位点迁移，不是工具错误。
- 分项证据见 `docs/validation-0.4.0.md`。

## 升级注意

- 0.3.0 的链路行为不变；`siesta.dscf` 缺省关闭，`contacts` 只写计划。
- `molecule_dscf` 的结果 schema 是 `smj.siesta-dscf.v2`（0.4.0 开发期的 `v1` 结果
  不再被 `smj report` 读取）——这是口径修正，不是格式兼容问题。
- 仍需要可选的 `[siesta]` extra（`netCDF4>=1.6`、`matplotlib>=3.7`）与集群上的
  SIESTA/TranSIESTA/TBtrans；AIMS 路线依赖不变。

## 已知限制

- SIESTA 侧 FDF 未启用色散（AIMS 默认 TS-vdW），两后端接触距离/结合能不能直接互比。
- bpy 横向 k 未收敛（3×3/5×5 值视为未收敛）；电极固定 6 个 principal layer，厚度轴未扫描。
- 接触矩阵只完成了 flat 一支；adatom 中止，trimer/pyramid 只做了 plan 级校验。
- ΔSCF 是**气相垂直**量，不是器件里的充电能；EA 对基组敏感，DZP 给出负值，
  要报 EA 需先扩基。`smj report` 单列一节，不改变 `physics_verdict`。
- 开壳层判据族未校准（`multiplicity>1` 一律 `inconclusive`）；热导只到简谐，`ZT_total` 不可得。
- AIMS 链未在 0.4.0 上重做端到端整链验证（最近一次整链验证是 0.2.0 的三体系）。

## 安装

```bash
python -m pip install smj_toolkit-0.4.0-py3-none-any.whl
smj --version   # smj 0.4.0
smj verify      # 七项自检
```

## 附件

| 文件 |
|---|
| `smj_toolkit-0.4.0-py3-none-any.whl` |
| `smj_toolkit-0.4.0.tar.gz` |

大小与 sha256 见 GitHub Release 的附件列表。本文件随 sdist 分发，因此不写入
sdist 自身的字节数与哈希——那会构成自指。

CI（`.github/workflows/ci.yml`）在 Ubuntu 3.10–3.14 与 Windows 3.12–3.14 上跑
pytest，并做 wheel/sdist 构建与安装冒烟；**CI 未绿不得发布**。
