# 0.4.0 开发计划：smj contacts（接触构型矩阵）与 molecule_dscf（ΔSCF IP/EA）

- 日期：2026-11-29
- 状态：待批准（批准前不写实现代码）
- 目标版本：0.4.0
- 范围：两个功能都**只做 SIESTA/TranSIESTA 后端**；FHI-aims 链不动。
- 前置：0.3.0 已发布（tag `v0.3.0`，master `81900af`）。

---

## 1. 范围与不做的部分

| 项 | 本轮做 | 本轮不做 |
|---|---|---|
| 接触构型 | `smj contacts plan`（合法矩阵）+ `smj contacts compare`（只读对照） | 命令内提交作业（执行交给 `scan_convergence.py run --yes`）、预摆放位姿枚举 API、AIMS 接触 |
| ΔSCF | 可选阶段 `molecule_dscf`：气相垂直 IP/EA/U，默认关闭 | 结级充电能、门控、有限偏压、AIMS 的 IP/EA |
| 发布 | 进 CHANGELOG `Unreleased` | PyPI 上传、版本号改动（等实现完再定 0.4.0/0.4.0rc1） |

两个功能都遵守 AGENTS.md：**不默认加跑任何对照/扫描**。`contacts plan` 只写计划不提交；矩阵执行必须 `--yes`。

---

## 2. C① `smj contacts`

### 2.1 现状与缺口（证据）

- 接触配置已经存在：`src/smj/siesta/geometry.py:73-109 _contact(cfg, lead, phase, sign)`，键 `motif/site/height/movable_tip_atoms`；`motif ∈ flat/adatom/trimer/pyramid`；flat 的 `site` 只能是 `top/bridge/fcc/hcp`（缺省 `top`），非 flat 的 site 由几何固定（adatom→`apex`，trimer→`center`，pyramid→`apex`）；trimer/pyramid 要求 `min(nx, ny) ≥ 2`；`height` 缺省 2.35 Å。
- 矩阵生成已经存在：`scripts/scan_convergence.py plan smj.yaml --axis contact.left.motif=... --out scan/`，变体配置写盘时会回读自检（`_verify_variant`）。
- 缺口只有两个：
  1. 轴的**合法性**没人管：`--axis contact.left.site=top` 配 `motif=trimer` 会在建几何时抛 `ValueError`（要跑完前两个阶段才炸）；两边同构型要手写两套轴。
  2. 没有**跨构型对照器**：现在只能自己翻各 run 的 `results.json`，看不出「位点迁移了，所谓 motif 并不是实际接触」。
- 既有先例：`src/smj/siesta/kconv.py` 是「纯比较器、不提交」的样板；`smj thermal-compare` 是「先比协议再比数」的样板。`src/smj/junction/contacts.py:351 enumerate_contacts()` 是**预摆放位姿**枚举（未接入任何命令），不是本功能的矩阵——本功能枚举的是「要提交的接触配置」，两者不混。

### 2.2 命令面

```
smj contacts plan -c smj.yaml \
    --motif flat,adatom,trimer \
    --height 2.2,2.35,2.5 \
    [--site top,bridge] [--side left|right|both] \
    [-o scan/] [--max-variants 32]
```

- 展开规则
  - 轴：`contact.<side>.motif` × `contact.<side>.height`；`--site` 仅在**所有 motif 都是 flat** 时允许，作为第三轴 `contact.<side>.site`。
  - `--side both`（默认）：轴只写在左电极，写出计划前把 `contact.left` 子树复制到 `contact.right`（两边同构型）；`--side left|right` 只改一侧。
  - 非 flat 模式下传 `--site` 直接报错，错误信息列出「该 motif 的 site 由几何固定」。
  - `height` 必须 > 0；`motif` 未知值报错。
  - 变体数超过 `--max-variants`（默认 32）报错，提示每个变体是一次完整六阶段链的代价。
  - 基线电极 `in_plane` 不满足 trimer/pyramid 的 `min(nx,ny) ≥ 2` 时，在 plan 阶段就报错（读基线配置算，而不是等集群炸）。
- 输出：与 `scan_convergence` 相同 schema（`smj.convergence-scan.v1`）的 `scan.json` + 每变体 `smj.yaml`；结尾打印下一步 `python scripts/scan_convergence.py run <scan.json> --yes`。
- 公共机件的复用方式：把 `scripts/scan_convergence.py` 的**纯计算/写盘核心**抽到新模块 `src/smj/scan.py`（`build_plan/write_plan/load_manifest/variant_metrics/compare_axis/table/typed/parse_axis/set_path/get_path/_verify_variant`），脚本保留 CLI 外壳并 `from smj.scan import ...`。
  - 理由：wheel 不含 `scripts/`，安装后的 `smj contacts` 无法 import 脚本；复制一份路径绝对化/回读自检逻辑必漂。
  - 兼容：`python scripts/scan_convergence.py …` 的命令行与输出不变；`tests/test_scan_convergence.py` 继续按路径加载脚本。

### 2.3 `smj contacts compare`

```
smj contacts compare scan/scan.json [--json] [--out FILE]
smj contacts compare <run-dir> <run-dir> ...
```

每变体一行，列：

| 列 | 来源 |
|---|---|
| 变体名 / intended motif, site, height | `scan.json` 变体 values；复核 `siesta_junction_relax/geometry.json` 的 `contacts.<side>`（`motif/site/height_A/anchor_id`） |
| achieved final_site / migrated / passed | `siesta_junction_relax/contacts.json`（缺失时回退 `junction_analyze/results.json["contacts"]`） |
| G/G0、S、E_F | `junction_analyze/results.json`（`G_over_G0/fermi_eV/...`） |
| 判定 | `results.json` 的工程/物理字段（只转述，不重判） |
| 协议指纹 | `spin`、`smearing_eV`、`tbtrans_kgrid`（`spectrum.json`：`kgrid`）、`results.json["upstream_sha256"]` 里的分子/电极/几何 sha256 |

规则：
- 指纹不同的行标注 `protocol-differs`，**不参与**「哪个构型更导」的排序，只报数值。
- `migrated=true` 的行显式标「位点迁移：实际接触已不是 intended motif」，该行数值仍列出但不进分组统计。
- 分组统计：按 motif 给 G/G0 的 median/min/max（只用 migrated=false 且指纹一致的行）。
- 不判「最优接触」，不写 physics verdict；裁决留给 `smj review`。
- `--json` 输出 schema `smj.siesta-contacts.v1`（本功能自己的比较结果，不冒充 scan.json）。

### 2.4 文件与测试

- 新增：`src/smj/scan.py`（抽取）、`src/smj/siesta/contacts.py`（plan/compare）、`tests/siesta/test_contacts_matrix.py`
- 修改：`scripts/scan_convergence.py`（薄包装）、`src/smj/cli.py`（`contacts` 子命令 + 两个 handler）、`README.md` 命令表、`docs/README.md` 索引
- 测试：
  - 抽取后 `tests/test_scan_convergence.py` 原样通过；
  - plan 合法性矩阵（flat×site 合法、trimer+site 报错、in_plane<2 报错、上限报错、both 镜像）；
  - compare 用四个假 run 目录（正常/迁移/协议不一致/缺 results）各断言一行；
  - 抽取前后对同一基线 `smj.yaml` 的 `plan` 输出做归一化比对（路径绝对化后 JSON 相等）。

### 2.5 风险

- 抽取 `scan_convergence` 是唯一有回归风险的动作 → 独立提交（第 1 步），先让现有测试与冒烟通过，再动 contacts。
- 每个变体是一次完整链（SIESTA 端到端按 0.3.0 验证约数小时级）→ 默认上限 32 + `plan` 末尾明确打印变体数与成本提示。

---

## 3. C② `molecule_dscf`（ΔSCF IP/EA）

### 3.1 定义

同一几何（`molecule_opt/opt.xyz`，单点 `MD.Steps 0`）、同一立方超胞、同一基组/网格/XCF：

```
IP = E(cation)  − E(neutral)
EA = E(neutral) − E(anion)
U  = IP − EA = E(cation) + E(anion) − 2·E(neutral)
```

这是**气相垂直** IP/EA，不是器件里的充电能；报告里必须这么写，不能和结内 E_F 对齐混为一谈。

### 3.2 配置

```yaml
siesta:
  dscf:
    enabled: false
    cation_multiplicity: null   # null = 按规则推
    anion_multiplicity: null
```

- 多重度规则：中性 `multiplicity == 1` 时，阳/阴离子缺省 `2`；中性 `multiplicity != 1` 且未显式给两个值时 **报错**，要求用户写明——开壳层 ΔSCF 的初态选择有歧义，不猜。
- 校验：`transport.backend` 必须是 `transiesta`；`molecule.charge` 必须为 0（中性基态）；`dscf` 段未知键报错（走 `known_keys`）。
- 默认关闭：`enabled: false` 时 `smj plan/run/status/report` 的行为与 0.3.0 逐字节一致。

### 3.3 阶段契约

- `name = "molecule_dscf"`，`depends = ("molecule_opt",)`，`needs_submit = True`，`outputs = ("dscf.json",)`。
- 位于链路 `molecule_opt → molecule_dscf → siesta_electrode → …`，**仅在 enabled 时出现**：
  - `state.order` 由 `state.extra["stages"]["molecule_dscf"]` 决定，`_state_for(config)` 每次从配置同步该标记（旧 `state.json` 没有标记 = 关闭，零迁移）；
  - `stage_range(..., dscf=False)` 增加参数，`runner.run` 传入配置值；
  - `normalize_stage` 接受新名字，`smj stage molecule_dscf --run` 始终可用（单独补跑）。
- 生成输入（同一 stage 目录，扁平文件，便于现有远端上传/回取逻辑）：
  - 复用 `_fdf()` 生成 `neutral.fdf` / `cation.fdf` / `anion.fdf`（不复制 XC/MeshCutoff/PAO.BasisSizes 逻辑）；
  - 三个 FDF 除 `NetCharge 0/+1/−1`、开壳层 `Spin.Fix true` + `Spin.Total (mult−1)`、`SystemLabel` 外完全相同；
  - 一个 `sub_siesta.sh` 顺序跑三次，日志 `neutral.out / cation.out / anion.out`（SIESTA 的 SystemLabel 取 fdf 文件名），最后写 `output.sha256`。
- 输入指纹：`opt.xyz` sha256、`molecule.json` 的 files 摘要、三个 fdf 的 sha256，沿用 `input.sha256` + `protocol.json` 契约。

### 3.4 collect 验收（缺一项即 StageError，不静默降级）

1. 三份日志都过 `convergence()`（版本、End of run、SCF cycle converged）；
2. 三份总能都解析成功（见 3.5）；
3. 三个 `.XV` 读回的最终几何两两一致（容差 1e-6 Å），cell 相同，且等于 `opt.xyz` 的几何（单点，不该动）；
4. 带电两份日志必须含 `madelung: Charged system with SC cell`（与 `molecule_opt` 同口径），否则报错；
5. 带电态必须能确定 `Emadel` 的来源：日志 `siesta: Emadel`（eV）→ 被搬出的 `<state>.OUTVARS.yml`（Ry）→ 立方胞解析式；来源记进 `madelung_source`，解析式兜底时写 warning。

### 3.5 总能量解析（唯一需要实测确认的函数）

仓库里没有 SIESTA 输出样本（`demo/` 只有 FHI-aims；`runs/*/siesta*` 的 `.out` 不随包分发，`.tmp/` 被沙箱拒绝），所以实现按优先级接受三种写法，取**最后一次**匹配：

1. `siesta: E_KS(eV) = <num>`
2. `siesta: Etot    = <num> Ry`（×13.605693122994 eV/Ry）
3. `Total = <num> eV`

全都不中 → `StageError("无法解析总能；日志尾部 40 行：…")`。首次集群验证时用真实 5.4.2 日志确认格式，把样本片段加进测试 fixture 和本文档附录；若格式不同，只改这一个函数。

**实测后的口径修正（2026-11-30，核实 5.4.2 源码）**：`Src/madelung.f` 计算
`Emad = q²·α/(2L)`（Ry），`Src/m_energies.F90` 把它加进 `Etot`——日志里的总能
**已含** Madelung 项。因此 `ip_eV/ea_eV/u_eV` 直接由这套总能相减得到；
`ip_uncorrected_eV/...` = 「总能 − Emadel」，只作诊断。`Emadel` 的数值不在
`madelung:` 行，而在 `siesta: Emadel` 与 `OUTVARS.yml` 里。

### 3.6 产物与报告

`dscf.json`（schema `smj.siesta-dscf.v2`）：

```
states: {neutral|cation|anion: {charge, multiplicity, geometry_sha256,
                              energy_eV,              # 已含 Emadel
                              energy_uncorrected_eV,  # 总能 − Emadel
                              madelung_eV, madelung_source,
                              energy_format, scf_iterations, moment_muB, converged}}
ip_eV, ea_eV, u_eV                              # 由日志总能直接相减
ip_uncorrected_eV, ea_uncorrected_eV, u_uncorrected_eV
madelung_applied, madelung_note, warnings, scope
protocol: {siesta_version, xc, mesh_cutoff_ry, basis, spin, cell_A, vacuum_ang,
           source_geometry, opt_xyz_sha256}
```

- `smj report` / `smj review` 读到 `dscf.json` 时加一节「ΔSCF IP/EA（气相垂直，非器件充电能）」；
- **不改变**现有电子链的 `physics_verdict`——IP/EA 判据族尚未校准，不能拿未校准的门给结论。

### 3.7 测试

- 单元：能量解析三格式 + 失败路径；多重度规则（singlet→2/2；triplet 无显式→ConfigError）；`state.order` 开关；`stage_range` 开关；`dscf.json` schema。
- collect 拒绝路径：某态未收敛、几何不一致、缺 Madelung 行、缺能量行。
- 集成：伪造三份最小 `siesta.out` + `.XV` 走 prepare→collect（沿用 `tests/siesta` 现有 fake 套路），断言 IP/EA/U 数值与 raw/corrected 两套。
- 不提交任何真实作业。

---

## 4. 交付顺序与验收

1. **refactor**：抽 `src/smj/scan.py` + 脚本改薄包装；pytest 全绿 + 脚本冒烟 → 单独提交。
2. **feat C①**：`smj contacts plan|compare` + 测试 + README 命令表。
3. **feat C②**：`molecule_dscf` + 配置 + 测试 + README 命令表 + report 一节。
4. **docs**：本文进 `docs/README.md`；`CHANGELOG.md` 加 `Unreleased`；`validation-0.4.0.md` 等有真实 run 再写（没有 run 不写数字）。
5. 版本号与发布方式（0.4.0 直接发 / 先 rc）留到实现完成时再定。

验收口径：
- `pytest` 相对 0.3.0 基线不降（Linux 1067 passed / 2 skipped / 2 deselected；本机 Windows 的 10 failed + 26 errors 是环境限制，不得新增）；
- `smj contacts plan` 在 demo 配置上产出合法矩阵且**不提交任何作业**；
- `smj plan` 在 `dscf.enabled: false/true` 时分别显示 6/7 个阶段，`status`、`report` 不因新阶段崩溃。

---

## 5. 明确不做（本轮）

- FHI-aims 侧的接触矩阵与 IP/EA；
- `junction/contacts.py` 的预摆放位姿枚举接入命令（另立项）；
- 结级充电能、门电压依赖、有限偏压下的 ΔSCF；
- 用 IP/EA 改现有 `physics_verdict`；
- PyPI 发布。
