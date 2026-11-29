# smj-toolkit 0.3.0 发布说明

> GitHub Release 正文草稿：标题 `smj-toolkit 0.3.0`，Tag `v0.3.0`。
> 附件为 `dist/` 下的 wheel 与 sdist（文件名见文末）。
> 本文件随 sdist 分发，因此不写入自身构建产物的 sha256——哈希由发布者在构建后核对。

## 亮点

- **新增 SIESTA/TranSIESTA 零偏压电子输运路线**：`transport.backend: transiesta` 六阶段
  `molecule_opt → siesta_electrode → siesta_junction_relax → transiesta_scf → tbtrans_te → junction_analyze`，
  与 FHI-aims 路线共用 `smj plan/run/status/report/review`；`smj report`/`smj review`
  对两种后端各走独立证据链。
- **电极、几何与 SCF 复用**：`siesta.electrode_reuse` 让不同分子复用同一份已收敛电极；
  `siesta.reuse_relax_from` 换横向 k 时只重建电极与器件 SCF；`siesta.reuse_scf_from`
  只加密 TBtrans 的 k 网格（复用 `device.TS.HSX`），`scf.json` 的 `reused_from` 留痕。
- **屏蔽与 k 点判据**：器件 SCF 按 Au 层解析 Mulliken 电荷，输出最外两层 Δq 与电极
  层间 spread；`smj siesta-kconv BASE REFINED` 比较两个 run 的 `G/G0`（默认 1% 容差）。
- **热导修正**：lead 层序修复（nap-sh 的 300 K `G_ph` 15.9264 → **13.7166 pW/K**）、
  截断轴改面内最小像（8/10/12 Å 逐位相同，撤回旧「23% 散布」结论）、新增
  `environment.json` 环境清单、`smj thermal --sensitivity` 与 `smj thermal-compare`。
- **自旋链**：`molecule.fixed_spin_moment` 缺省改为 `null`（破缺对称单重态默认释放
  净磁矩）；TE.dat 每个能量点的通道数硬校验，缺列/坏值直接报行号。

## 验证

- Linux 全量测试 **1067 passed, 2 skipped, 2 deselected**（gpu1，Python 3.12.12）。
- SIESTA 路线在 bpy 与 ppd 两套平坦 Au(111) 接触上端到端跑通：工程判定均通过，
  物理判定均 `inconclusive`；bpy `G/G0 = 1.814×10⁻³`（3×3），ppd `0.4440`（3×3）。
- 横向 k：bpy 3×3→5×5 **+22.853%**、5×5→7×7 +5.646%，数值判据 `failed`；
  ppd 3×3→5×5 **−0.726%**，`passed`。两套 5×5 的屏蔽均通过（最外两层 |Δq|<10⁻³ e）。
- 热导、自旋与判据口径的分项证据见 `docs/validation-0.3.0.md` 与其中的分项记录链接。

## 升级注意

- **与 0.3.0rc1 代码完全相同**：配置键、CLI、判据与产物格式不变，既有 rc1 配置与 run
  无需迁移；只需更新版本号。
- SIESTA 路线需要可选的 `[siesta]` extra（`netCDF4>=1.6`、`matplotlib>=3.7`）与
  集群上的 SIESTA/TranSIESTA/TBtrans；AIMS 路线依赖不变。
- 本次没有破坏性变更；`thermal` 的 lead 层序修复会改变单 A 层近似的 `G_ph`
  （15.9264 → 13.7166 pW/K），旧 run 需要按新口径重算比较。

## 已知限制

- SIESTA 侧 FDF 未启用色散（AIMS 默认 TS-vdW），两后端接触距离/结合能不能直接互比；
  SIESTA 的 G/G0 只在「无色散」口径内成立。
- bpy 横向 k 未收敛（3×3/5×5 值视为未收敛）；电极固定 6 个 principal layer，厚度轴未扫描。
- 热导只到简谐，无热整流；热导器件是周期板、与电子链的金字塔团簇不同构，
  `ZT_total` 不可得；主层 L=2/L=3 数字已撤回。
- 开壳层判据族未校准（`multiplicity>1` 一律 `inconclusive`）。
- AIMS 链未在 0.3.0 上重做端到端整链验证（最近一次整链验证是 0.2.0 的三体系）。

## 安装

```bash
python -m pip install smj_toolkit-0.3.0-py3-none-any.whl
smj --version   # smj 0.3.0
smj verify      # 七项自检
```

## 附件

| 文件 |
|---|
| `smj_toolkit-0.3.0-py3-none-any.whl` |
| `smj_toolkit-0.3.0.tar.gz` |

大小与 sha256 见 GitHub Release 的附件列表（`git tag -n` 的 tag 说明里也记了一份）。
本文件随 sdist 分发，因此不写入 sdist 自身的字节数与哈希——那会构成自指。

CI（`.github/workflows/ci.yml`）在 Ubuntu 3.10–3.14 与 Windows 3.12–3.14 上跑
pytest，并做 wheel/sdist 构建与安装冒烟；**CI 未绿不得发布**。
