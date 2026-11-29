# smj-toolkit 0.3.0 验证记录

> **结论先行**：0.3.0 是 0.3.0rc1 的定版，代码与 0.3.0rc1 相同，没有新功能或行为变更。
> 已验证范围是：Linux 全量测试 1067 通过、SIESTA 零偏压路线在 bpy/ppd 两套体系上端到端
> 跑通（工程判定通过、物理判定 `inconclusive`）、横向 k 与屏蔽判据、以及热导/自旋侧的
> 单元与集成回归。**数值收敛不等于物理有效**，本文件把两者分开写。

## 1. 发布前置核对

| 项 | 结果 | 证据 |
|---|---|---|
| 版本号三处一致 | ✅ | `pyproject.toml`、`src/smj/__init__.py`、README 安装示例均为 `0.3.0`；`smj --version` 输出 `smj 0.3.0` |
| 内核台账 | ✅ | `python scripts/gen_junction_provenance.py --check`：40 个文件一致（本次未改 `smj/junction/`） |
| demo 数值基线 | ✅ | `python scripts/gen_demo_reference.py --check`：4 份谱，最大相对偏差 `0.00e+00` |
| Linux 全量测试 | ✅ | 2026-11-28 gpu1 登录节点（Python 3.12.12 / pytest 9.0.3，`PYTHONPATH=src python3 -m pytest -q`）：**1067 passed, 2 skipped, 2 deselected**，无 failed/error；2 个 skip 因未装 `rdkit` |
| Windows 本地复跑 | ⚠️ 环境限制 | 本机（Python 3.12.10，DSH 沙箱）**1046 passed, 10 failed, 26 errors, 2 deselected**；失败项均为 DSH 文件沙箱 `PermissionError` 与无登录 shell 的 `TransportError`，数量与 0.3.0rc1 记录一致，无新增失败 |
| 构建产物 | ✅ | `smj_toolkit-0.3.0-py3-none-any.whl`（636816 字节，RECORD 131 条自检通过；字节只由源码决定，可复现）、`smj_toolkit-0.3.0.tar.gz`（固定时间戳；其字节数随 docs 内容变化，不在此处固定，发布时以附件清单为准） |
| 安装冒烟 | CI 覆盖 | 本机沙箱 `pip --target`/`venv ensurepip` 受 WinError 5 限制；由 GitHub Actions 的 wheel/sdist 构建 + 安装冒烟步骤兜底（`ci.yml`） |

## 2. 0.3.0 交付内容（与 0.3.0rc1 相同）

- **SIESTA/TranSIESTA 零偏压路线**：`transport.backend: transiesta` 六阶段
  `molecule_opt → siesta_electrode → siesta_junction_relax → transiesta_scf → tbtrans_te → junction_analyze`，
  与 AIMS 路线共用 `plan/run/status/report/review`。
- **电极与几何复用**：`siesta.electrode_reuse`、`siesta.reuse_relax_from`、
  `siesta.reuse_scf_from`（只换 k 时复用已收敛 SCF，只重建 TBtrans 输入）。
- **屏蔽**：器件 SCF 按 Au 层解析 Mulliken 电荷，输出最外两层 Δq 与电极层间 spread。
- **`smj siesta-kconv BASE REFINED`**：两个 run 的 `G/G0` 比较，默认容差 1%。
- **热导**：lead 层序修复、截断轴面内最小像、`environment.json` 环境清单、
  `smj thermal --sensitivity`（η/步长扫参、η→0 外推）、`smj thermal-compare`。
- **自旋**：`molecule.fixed_spin_moment` 缺省 `null`（BS 单重态默认释放净矩）；
  TE.dat 每个能量点的通道数硬校验。

## 3. SIESTA 路线（2026-11-27/28，gpu1 真实运行）

### 3.1 端到端

| run | 分子 | 锚定 | 分子/散射区原子 | 接触高度 | 电极 |
|---|---|---|---|---|---|
| `bpy-siesta-flat` | bipyridine（family `BPY`） | N / N | 20 / 164 | 2.35 Å | 新建 `3x3x6` |
| `ppd-siesta-flat` | p-phenylenediamine（family `BDA`） | N / N | 16 / 160 | 2.55 Å | 复用 bpy 电极 |

两例分子优化各 4 次 SCF 收敛，最大力 0.012088 / 0.017451 eV/Å；六阶段全部完成，
阶段产物 sha256 闭环，`smj report` 的工程核对通过。两例 `physics_verdict` 均为
`inconclusive`——证据链完整不代表物理量已被外部实验证实。

### 3.2 横向 k 收敛（数值判据，容差 1%）

| 体系 | 3×3 | 5×5 | 5×5 → 7×7（仅 TBtrans） | 判定 |
|---|---|---|---|---|
| bpy | 1.814203377×10⁻³ | 2.228801541×10⁻³（+22.853%） | 2.354640452×10⁻³（+5.646%） | **failed**：两档都超 1%，3×3/5×5 值只能视为未收敛 |
| ppd | 0.4439993888 | 0.4407773409（−0.726%） | — | **passed**（仅数值口径） |

7×7 用 `siesta.reuse_scf_from` 复用 5×5 的器件 SCF，只跑 TBtrans，所以再加密的机时
成本只在 TBtrans 一侧。BZ 加密会抬高费米能：bpy 器件 E_F 0.1981 → 0.2679 eV，
ppd 0.1793 → 0.2713 eV（约 +92 meV），这也是 G 变化的一部分来源，不能只看 G 的百分数。
电极厚度固定为 6 个 principal layer，厚度轴**未扫描**。

### 3.3 屏蔽

两套 5×5 运行的 Mulliken 屏蔽均 `passed`：最外两层 |Δq| < 10⁻³ e，远低于 0.05 e 判据；
电极层间 spread 同样在判据内。

### 3.4 判定口径

`smj siesta-kconv` 只判**数值收敛**；`physics_verdict` 仍由 `smj review` 的物理判据给出。
bpy 的 `failed` 是数值判据失败，不等于物理上不可信；ppd 的 `passed` 也只说明 k 网格够密，
不构成实验有效性证据。

## 4. 热导与自旋侧

### 4.1 热导（nap-sh，η = 0.05 meV）

- **lead 层序修复**：`lead_fc.npy` 原按「参考层 0 → 参考层 1」排列，`thermal_analyze`
  却按 `K(1,0)` 使用；修正后 300 K `G_ph` 从 **15.9264 变为 13.7166 pW/K**。
- **η 敏感性**：η = 0.3/0.2/0.1/0.05 meV → 12.37/13.12/13.61/13.72 pW/K（饱和形态）；
  η→0 外推 13.82 pW/K。能量步长引起的相对变化低于判据底噪。
- **截断轴**：改用面内最小像后 8/10/12 Å 原子里程逐位相同；原先「23% 散布」
  「4.3% shortfall」「10 Å 未收敛」的结论全部撤回。
- **主层厚度**：6 层胞是 A–B–C 堆垛且带面内位移，B 位行块不能由 A 位平移得到
  （`max|K(0,5)−K(0,1)ᵀ| = 1.768` vs `max|K(0,1)| = 1.597` eV/Å²），因此
  L=2 = 11.121、L=3 = 11.376 pW/K 与「不需要重算」的结论**全部撤回**。

### 4.2 自旋（TTF⁺ 模型结，2026-11-19/21 的 run）

- 同一 88 原子几何、同一边界条件下，钉住 S=1/2（`fixed`）与不钉（`release`）两个解
  总能差 `E(release) − E(fixed) = +0.00014254 Ha = +3.88 meV`，钉住解反而略低。
- 两个解都没有把自旋留在分子上：`fixed` 解 98.9% 的 1 μB 在电极（Hirshfeld 0.9881，
  Mulliken 0.98961，两种分区一致到 10⁻³），分子只占 0.55%；`release` 解收敛到 S≈0。
- 结论：本几何下「TTF⁺ 自由基在结中存活」不成立；这是离域/屏蔽的结果，不是初猜问题。
  该结论对接触构型（`axis` 与 `lone_pair`）不敏感。
- 这些整链证据来自 0.2.x 时点的 run；0.3.0 的默认值变更（`fixed_spin_moment: null`）
  由单元/集成回归覆盖，**未重跑整链**。

## 5. 未验证与已知限制

1. **SIESTA 无色散**：FDF 只写 PBE GGA，未启用 vdW/DFT-D；AIMS 路线默认 TS-vdW，
   两后端的接触距离与结合能不能直接互比，SIESTA 的 G/G0 只在「无色散」口径内成立。
2. **bpy 横向 k 未收敛**；电极厚度轴未扫描。
3. **热导只到简谐**：无热整流；热导器件是周期板、与电子链的金字塔团簇不同构，
   `ZT_total` 不可得；主层 L≥2 缺实测行块，现行 `G_ph` 只是单 A 层近似。
4. **开壳层判据族未校准**：`multiplicity > 1` 一律 `physics_verdict=inconclusive`。
5. **AIMS 链未在 0.3.0 上重做端到端验证**：0.3.0 的 AIMS 侧改动只有自旋通道校验与
   热导修正，由单元/集成回归覆盖；0.2.0 的三体系数字仍是 AIMS 链最近一次整链验证。
6. **有限偏压、SOC、本征通道、局域电流、隐式溶剂**均未实现（不在 0.3.0 范围内）。

## 6. 复现

```bash
# 测试与基线
PYTHONPATH=src python3 -m pytest -q                                  # Linux 全量
python scripts/gen_junction_provenance.py --check
python scripts/gen_demo_reference.py --check
python scripts/build_wheel.py --check --sdist

# SIESTA 路线：见两篇分项记录（含完整 yaml 与作业文件）
#   docs/validation-siesta-2026-11-27.md
#   docs/validation-siesta-kconv-2026-11-28.md
```

分项记录的边界与逐项复现命令不在本文件重复；数值与判定以两篇记录为准。
