# 可信度工程开发计划（2026-12-09）

> 目标：**让 `smj` 的输出从"一个数"变成"一个数 + 一个可解释的区间 + 一句正确的判定"**，
> 并且让这个区间在报告里**不能靠人肉补**。
>
> 起点：见 2026-12-09 讨论（准确 / 精确 / 灵敏三轴的术语与现状）。核心判断是——
> 本项目的**强项是精密度**（哈希链、协议快照、fail-closed、demo 基线、跨内核对账），
> **弱项不是准确性本身，而是准确性还没有被命名成一个可以报的数**。
>
> 基线：`master` @ 0.4.2（`JUDGMENT_SCHEMA = smj.judgment.v2`）。
> 估算口径与 [dev-plan-near-term.md](dev-plan-near-term.md) 一致（人日按 2026-11 发布节奏折算）。

---

## 0. 三条硬约束（决定了任务排序）

**C-a 零集群优先。** 本计划前 14 个任务中只有 C13 需要碰集群，其余全部从**已存在的 run 目录**
回读或纯代码。理由：可信度缺口主要是"没报"，不是"没算"。这与 AGENTS.md 的"只跑用户明说的"
天然一致——报区间不需要新作业。

**C-b Type A / Type B 必须分行，不许平方和。**
数值噪声（求积、SCF 残差、k 点、网格）互相独立，可 RSS；
方法误差（泛函、基组档、锚定化学、团簇尺寸）**同向、共模**，RSS 会把 25× 的系统偏差
压成"看起来很小"。预算表必须两栏，B 栏只给单边带，不给"±"。

**C-c 判定结果一个字节都不许漂。** 任何给 `CRITERIA` 加字段的改动，
`python scripts/gen_demo_reference.py --check` 必须仍通过；判定指纹必须升版
（`JUDGMENT_SCHEMA` → `smj.judgment.v3`），旧 manifest 强制重判一次。
新增字段只允许**追加**，不允许改既有数值语义。

---

## 1. 五条工作线

### T1 不确定度预算（最高价值，零集群）

| ID | 任务 | 落点 | 人日 | 集群 |
|----|------|------|------|------|
| **C0** | **E_F 灵敏度诊断**：用同一份 `TE.dat` 在 `E_F ± 10 meV` 重算 G 取差分得 `dlnG/dE_F`；反解“要把 G 拉到文献中心值需移多少 eV”，把偏差归因到「能级对齐/泛函」还是「接触构型」 | `src/smj/analysis.py` 新增 `fermi_sensitivity()`；CLI `smj analyze --fermi-sensitivity`（**✅ 2026-12-09 完成**：8 项测试、全量 1345 项通过、demo 基线未漂） | 0.5 | 0 |
| C1 | `smj budget` 预算引擎：读一个 run + 一组同源变体目录，输出分项标准不确定度；含 `richardson()/gci()` 纯函数与加密比前置校验 | 新增 `src/smj/uncertainty.py`（`SCHEMA = "smj.uncertainty.v1"`），复用 `scan.py:38` 的 `METRICS` 与变体回读（**✅ 2026-12-09 完成**：`richardson()/two_level_rect()/combine_type_a()/assert_same_protocol()/budget()` + `smj budget` 子命令，11 项测试） | 2.5 | 0 |
| C2 | 报告新增 `## 0.3 不确定度`：**两栏并列**——A 类合成值 + B 类单边带，永不合并；附主导项与 `not_assessed` 清单 | `src/smj/report.py`（**✅ 2026-12-09 完成**：插在 §0.2 之后、§1 之前以保持编号顺序；`_uncertainty_summary()` 收预算、`_render_uncertainty_section()` 出两栏；预算缺失时显式写"未做预算"而不是省略；6 项测试 `tests/test_report_uncertainty.py`。**已知缺口**：`siesta/report.py` 走独立渲染路径，transiesta run 的 0.3 节尚未接，等有 transiesta 预算产出时再补） | 1 | 0 |
| C3 | 协议一致性闸门：变体之间 `protocol_sha256` 不一致时，禁止合成，只能并列 | `src/smj/uncertainty.py` 内 `assert_same_protocol()`（**✅ 2026-12-09 完成**：`budget()` 已接入，跨协议变体只进 B 类单边带并在 `protocol` 块标注；测试 `test_assert_same_protocol_rejects_mixed`） | 0.5 | 0 |
| C14 | schema / 基线收口：`gen_demo_reference.py --update` 只允许新增键；demo diff 进 CI | `scripts/gen_demo_reference.py`（**✅ 2026-12-09 完成**：`diff_reference()` 拍平比较，写入侧既有值变化即拒绝并列出差异，`--force` 才覆盖；`--update` 为写入模式的显式写法；4 项测试 `tests/test_demo_update_guard.py`。**CI 半条本已存在**：`.github/workflows/ci.yml` 的 demo job 早已跑 `--check` 并用 annotation 报错，无需新增） | 0.5 | 0 |

**C0 为什么排第一**：它是唯一能**零成本把偏差归因**的计算——反解结果若落在 0.1–0.3 eV（PBE 能隙误差量级），偏差主要是能级对齐/泛函；若只要几 meV，则问题在接触构型/锚定化学。BDT 的 G 由 −0.339 eV 峰尾主导，这把刀已经架好，只差这一刀。它也是 C1 里 `E_F` 分项的唯一数据来源。

**2026-12-09 已下刀**（`runs/2cn/2cn`、`runs/bdt/bdt`）：2CN 在 `dlnG/dE_F=+2.84/eV` 下需 **+0.147 eV** 才能进文献带，属能隙量级 → 可解释；BDT `−4.65/eV`，而可平移区间内 G 的下限是 **0.041 G0**，即使把费米能推到合法边界也够不到 0.011–0.020 → **BDT 的 14–25× 偏差不是对齐问题**，主要来自共振权重/接触耦合。S 侧更尖锐：`∂S/∂E_F` 约 −4000 µV/K/eV，±10 meV 的对齐误差就能把 S 改变 30–40 µV/K，与 \|S\| 同量级。

**分项来源（全部来自已有产物，不需要新跑）：**

| 分项 | 类别 | 已有数据 |
|---|---|---|
| k 点 | A | bpy 3×3 / 5×5 / 7×7（`siesta/kconv.py`，`smj.convergence-scan.v1`） |
| 求积 / 步长 | A | η ∈ {0.05,0.1,0.2,0.3} meV、网格步长减半（实测 2.0–2.5%） |
| 能量窗 | A | `<system>-light/--tight`、301 点扫描 |
| 基组档 | **B** | light vs tight（`validation-light-vs-tight-2026-11-22.md`） |
| 团簇尺寸 | **B** | 37 vs 60 Au（**注意：换的是物理，见风险 R2**） |
| 泛函 | **B** | benchmark 表 PBE 4×–226× |
| 锚定化学 | **B** | 裸硫醇盐 vs H 饱和 vs Au 加合物（`benchmark-research-computational.md:145`） |

**报告 §0.3 的两栏铁律**（C2）：

```
A 类（可 RSS）   u_A = sqrt(Σ u_i²)      → 报 "G = 0.279 ± 0.0xx (k=1)"
B 类（单边带）   u_B = 逐项列出，不合成  → 报 "相对同锚定文献 +16%；相对实验 14–25×"
```

两栏之间**不许做任何算术合并**。理由见 D5。

**机械验收**：对 `runs/` 里 0.2.0 的 bdt / az / 2cn 三个目录跑 `smj budget --json`，
产出必须满足——(1) **至少 3 个 A 项有数，且其余 A 项显式 `not_assessed`**（2026-12-10 按实际
数据调整口径：k 点与杂化网格在既有 run 里没有成对扫描，要求 4 项有数等于把数据缺口当实现缺陷；
补 k 点成对 run 单列为后续项，不并入 C1）；(2) 所有 B 项显式出现在 `type_b` 栏且**没有合并进合成值**；
(3) 缺数据的项是 `"status": "not_assessed"` 而不是 0；(4) 任何走 GCI 的轴，
若加密比 r 不恒定则必须降级为 B 方法并在输出里标注 `"method": "two_level_rect"`（见附录 A §A.1）。

**2026-12-09 实测（bdt / az / 2cn）**：按 2026-12-10 调整后的口径，**验收 (1)–(4) 全部通过**——
三个 run 都是 **3 个 A 项有数**（E_F 对齐、能量窗、Landauer 积分）+ `siesta_quadrature` 显式
`not_assessed`；`k_points` 在三个 run 里同样 `not_assessed`（同一原因，见下），按新口径不构成
否决项，但**必须在报告里如实出现**，不许省略。缺口来源：这三个 run 从未做过 k 网格加密
（全仓只有 `runs/siesta-flat-pair/` 下三份 `kconv.json`，且每份只有 base/refined 两档），
也没有 η / MeshCutoff 的成对 run。**这是数据缺口，不是实现缺陷**：`TE.dat` 只能反推后处理
误差，反推不了 DFT 侧的离散化误差。补 k 点成对 run 是独立的后续项（要集群/重算），
不由 C1 承担。

**2026-12-10 机械复检（用户批准新口径后逐条跑）**：

| 口径 | bdt | 2cn | az |
|---|---|---|---|
| (1) A 类 assessed 项数 | 3 | 3 | 3 |
| (1) A 类 `not_assessed` 项 | `k_points`、`siesta_quadrature` | 同 | 同 |
| (2) B 项条数 / 其中带 `u` 的 | 4 / 0 | 4 / 0 | 4 / 0 |
| (3) `not_assessed` 却带数值 `u` 的 | 0 | 0 | 0 |

(4) 单独验证：`richardson([1,2,4], ratios=[1.6,1.4])` → `two_level_rect` 且
`reason="加密比不恒定"`；观测阶 p≤0、相邻两档相同、变号三条降级路径同样返回
`two_level_rect`。另修掉一个契约缺口：这些降级分支原先缺 `derived_order` 键，
调用方按索引取会 `KeyError`，现已统一为 `None` 并加回归测试
（`test_richardson_always_reports_derived_order`）。

由此得到两个可直接用的结论：

1. 三个体系的 A 类不确定度**几乎全部来自 E_F 对齐**：
   `u_A` = 0.0124（2cn，2.9%）/ 0.0202（bdt，4.7%）/ 0.0322（az，7.7%）dex；
   能量窗与积分网格两项都在 1e-9–2e-5 dex（`below_resolution` / `noise_limited`），
   也就是后处理本身在数值上已经精确，不再是不确定度来源。
2. 当前 1% 的收敛门限**低于不确定度地板**（最小的 2cn 也有 2.9%），
   所以继续收紧门限不会让结果更可信——先补 k 点与 η 的成对 run（属 C13 的集群范畴）。

B 栏实测：2cn 基组单边带 `[−0.004, +0.012]` dex；az `[−0.008, +0.107]` dex（tight 端 +28%）。
bdt 无 light/tight 变体，基组项如实 `not_assessed`。

### T2 判定灵敏度：保护带与"最脆弱闸门"（零集群）

| ID | 任务 | 落点 | 人日 | 集群 |
|----|------|------|------|------|
| C4 | `CRITERIA` 条目新增可选 `margin` 声明（判据值到 band 边界的距离口径），`_check()` 回填 `margin` | `src/smj/junction/criteria.py`（**✅ 2026-12-09**：`criterion_margin()` 按声明的 `mode` 算 `margin/relative/side`，`annotate_margins()` 在**归约处**统一补——只改 `criteria._check` 会漏掉 `validate.py` 与 `phonon/checks.py` 各自的构造器；15 条带 band 的判据已声明口径，其余 9 条报 `no_band`/`no_margin`/`no_value` 显式状态） | 1 | 0 |
| C5 | `physics_verdict()` 增 `nearest_flip`：哪个判据 margin 最小、需要多大扰动才翻 | `criteria.py`（**✅ 2026-12-09**：按 `|relative|` 排序，返回 `name/passed/margin/relative/unit/side/detail`；同时出 `margin_summary` 五种状态的计数） | 0.5 | 0 |
| C6 | 报告 `## 0.1` 增一行"最脆弱闸门 + 距翻转距离" | `report.py`（**✅ 2026-12-09**：`_flip_row()` 渲染成"`判据` 距上界余 x 单位；值再增 y% 即翻面"/"已越过下界 x（当前未过）"；manifest 白名单加 `nearest_flip`/`margin_summary`） | 0.5 | 0 |

**为什么要先于既有 P2-1/P2-2 做**：`te_fermi_quadrature`、`te_thermal_window_coverage`
也都要往 `CRITERIA` 加行（`dev-plan-near-term.md` P2-1/P2-2）。先做 C4 定字段，
再加判据，只改一次文件；反序会改两遍并且要重判两次。

**机械验收**：24 条判据里每条能报 `margin` 或显式 `no_band`；对 az 报出
`g_in_theory_band` 距上界 0.40 G0 的余量与"翻到 inconclusive 所需的相对变化"。

**2026-12-09 实测**：

- az 的 `g_in_theory_band`：G/G0 = 0.381，距上界 0.40 余 **0.019 G0**，相对
  变化 **4.99%** 即翻面；bdt 的 0.2789 对应 0.1211 G0 / 43.4%。
- 24 条判据的状态分布：13 条声明了 `margin` 口径、11 条无口径（判据本身无
  "距离"可言，如 `te_present`）。实跑 `validate_junction_run` 时 5 条取到数值
  （computed），其余为 `no_value`（emitter 不传 value，如 `phonon/checks.py`）。
  `ph_imaginary_modes` 是计数型判据（`count == 0`），没有距离语义，保持
  `no_margin` 显式状态，不硬凑一个数。
- **最脆弱闸门实测不是 G 判据，而是覆盖判据**：2cn/bdt 的
  `te_thermal_window_coverage` 覆盖 1.0、门限 0.95，余 5%；它对"值再减 5%"
  才翻。这也说明余量排序抓的是"离翻面最近"，不是"离物理真值最近"。
- `JUDGMENT_SCHEMA` → `smj.judgment.v3`（只追加 `nearest_flip`/`margin_summary`
  与每条 check 的 `margin`；归约口径未动，`gen_demo_reference --check` 零漂移）。

### T3 蜕变关系：把"不该有影响"的旋钮钉进 CI（零集群）

| ID | 任务 | 落点 | 人日 | 集群 |
|----|------|------|------|------|
| C7 | `metamorphic.py` + 关系登记表（含 `known_violation` ratchet） | 新增 `src/smj/metamorphic.py`、`tests/metamorphic/`（**✅ 2026-12-09**：三种关系 `invariance`/`bounded_change`/`known_violation`，五种结果 `passed`/`violated`/`known_violation`/`unexpectedly_passed`/`not_assessed`；关系与数据分离——关系在 `RELATIONS`，数据在 `metamorphic/dataset.yaml`；13 项测试） | 2 | 0 |
| C8 | 接进 `smj verify`（`cli.py:1709`），CI 跑 | `src/smj/cli.py`（**✅ 2026-12-09**：`--metamorphic`/`--dataset`，`violated` → error 退出 1、`unexpectedly_passed` → error、`not_assessed` → 单列 `SKIP` 不算失败；CI 的 wheel 冒烟步骤加 `smj verify --metamorphic`，13 项 pytest 也在常规 job 里） | 0.5 | 0 |

**首批三条关系：**

1. `tip_direction: axis → lone_pair` 在硫醇盐 BDT 上 **G 必须不变**（若变，说明接触没生效）。
2. Γ-only → k 点 **必须变**，且方向/幅度落在已测区间（+22.9% → +5.6% 单调收敛）。
3. 团簇 37 → 60 Au 收敛后 G 必须不变 —— **当前已知不成立**（1/spin 假峰把 T(E_F) 抬到 0.32/0.36），
   所以登记为 `known_violation`，用 ratchet 冻结（同 `KNOWN_GAPS` 的做法，`criteria.py:245`）。
   这条是**发现**，不是噪音：它证明"簇尺寸"不是数值轴而是物理轴（见 R2）。

**2026-12-09 实测**：

- 关系 2 有真实数据，且**通过**：`smj verify --metamorphic` 读出
  `bpy-k5`（+22.85%）→ `bpy-k5-tb7`（+5.65%），步长衰减约 4 倍。
- 关系 1、3 在本机**没有成对 run**（只有 `ttf-lone-pair`，没有 axis 对照；
  37/60 Au 的 spincheck 产物已不在磁盘），评测结果为 `not_assessed`，
  在 `smj verify` 里显示为 `SKIP` 而非 `FAIL`。`metamorphic/dataset.yaml`
  已把该补的两组 `a`/`b` 写成注释位置，补齐即可生效。
- 关系 3 的 `known_violation` 已进 `KNOWN_VIOLATIONS` 并有测试守着它必须
  出现在登记表里（防止改名后 ratchet 静默失效）。

### T4 准确性基准表与置信度分级（零集群）

| ID | 任务 | 落点 | 人日 | 集群 |
|----|------|------|------|------|
| C9 ✅ | 两张 benchmark 表转机器可读，`smj benchmark` 输出**双列**：同名锚定文献值 + 实验值 | 新增 `src/smj/benchmarks.py`（或 `benchmarks.json`）；源：`docs/benchmark-*.md` | 2 | 0 |
| C10 ✅ | `results.json` 增 `confidence: {numerical, physical, external}`，取值 `assessed / not_assessed` | `stages/junction_analyze.py` + `report.py` | 1 | 0 |

**双列是这一条的全部意义**：BDT 对 Strange 2008 PBE 0.24 是 **+16%**（好），
对实验 0.011–0.020 是 **14–25×**（差）。只报一列必然误导。报告里两列都印，
比值用 `×` 而不是 `%`（25× 用百分比读起来像 2500%）。

`confidence` 三档沿用 `smj-科学性要求与判定标准调研.md` 的提议，但**去掉 passed/failed 语义**——
它描述"评估到了哪一层"，不描述"好不好"。

**2026-12-09 实测**（四条，都是读出来的，不是估计的）：

1. C9 跑 BDT：`smj benchmark runs/bdt/bdt` → `G/G0=0.2789`；对 Strange 2008 PBE 0.24
   **×1.16**、Γ-only 0.37 ×0.75、GW 0.83 ×0.34、Toher LDA 0.23 ×1.21、GW+tip 0.010 ×27.9；
   对实验 Xiao 0.011 **×25.4**、Leary 0.020 ×13.9。两列并排，谁都能看出"同锚定之内
   算得准、离实验差一个半数量级"（详见 §0）。
2. 2CN 是反例：对 Markussen PBE 0.019 只有 **×0.070**（比文献低 14 倍），对实验 8.4e-5
   却高 ×15.8——同一个算例在两个方向上同时偏，说明 2CN 的偏差方向本身依赖锚定口径，
   不能用一个乘数概括。报告里保留原始比值，不做"平均错向"的修饰。
3. 两张表里有两条实验值是"名字相同、体系不同"：`2cn` 的 Miao 2022 5.3e-4（不同锚定），
   `az` 的 2,6-azulene 3.2e-4（异构体与锚定都不同）。它们被标 `comparable=False`，
   `smj benchmark` 单独列成"不可直接对标"，`az` 还额外交代"计算侧没有同锚定的文献锚点"。
4. C10 在真实 run 上的结论：BDT 的 `confidence` = `numerical assessed · physical assessed
   (11 gates) · external not_assessed`；2CN/AZ 同样 `external not_assessed`（没有
   `reproduction.json`）。**external 全灭不是缺陷，是事实**——三个算例都没有独立复现，
   报告里那句话就是在提醒这一点。

DOI 全部经 `paper_cite` 核对（7/7 命中）；首版凭记忆写错的 4 个 DOI 与 2 个期刊名已全部
按 `docs/benchmark-*.md` 与 DOI 注册表修正。

### T5 全局灵敏度（唯一需要集群，已于 12-09 批准排期）

| ID | 任务 | 落点 | 人日 | 集群 |
|----|------|------|------|------|
| C11 | 61 参数分类表：`scannable` / `frozen_with_source` / `model_constant` | `docs/parameter-classes.md` | 1 | 0 |
| C12 | `smj sensitivity plan`：复用 `scan.py` 变体机件，只出计划不提交（仿 `cli.py:851` 的 `contacts plan`），用 `resources.py:87` 折算机时 | `src/smj/sensitivity.py` | 1.5 | 0 |
| C13 | 真跑 Sobol（N(k+2) run）；按 AGENTS.md 已获明确同意 | — | 3–5 + 排队 | **已批** |

C11 是解锁点：AGENTS.md 现在一刀切禁"敏感性扫描"，根源是**没区分**该变的与该不变的。
有了分类表，"不该变的"进 T3（便宜、可 CI），"该变的"才需要 C13 的用户点头。

---

## 2. 里程碑与对既有计划的调整

| 日期 | 内容 | 与 `dev-plan-near-term.md` 的关系 |
|------|------|------|
| 12-10 | `v0.4.3` 发布、补 tag | 不变（P0-1/P0-2） |
| 12-11 → 12-13 | **C0** + C1（C0 半天先行） | 新增（C0 先回答"偏差归因到哪"） |
| 12-13 → 12-15 | C3 + C2 + C14 | 新增 |
| 12-16 → 12-18 | C4 → C6 | 新增，**提前于 P2-1/P2-2** |
| 12-19 → 12-22 | **`v0.5.0`**：只含 P1-1/P1-2（半无限电极） | **收窄**：可信度层不进 0.5.0 |
| 12-23 → 12-31 | C7 + C8 | **吸收 P3-2**（网格无关性判据 → 蜕变关系 2/3） |
| 01-02 → 01-09 | C9 + C10 + P2-1/P2-2 + 可信度层（C0–C6+C14），**`v0.6.0`** | 新增；P2 顺延至此 |
| 01-中 → 01-下 | C11 + C12 + **C13**（集群排队） | 已批准排期 |

**2026-12-09 已拍板：**

1. **可信度层不与 `v0.5.0` 同批发布。** `v0.5.0`（12-19）只含半无限电极 P1-1/P1-2；
   C0–C6 + C14 的代码在 12-18 前完成，但不进该 release，随 `v0.6.0` 发布。
   代价：可信度层要等约三周才进用户可见版本；收益：`v0.5.0` 的验证记录只覆盖电极一条线，
   发布风险不叠加。**注意**：12-19 之后代码库里已有预算/两栏报告，但 release note 里不出现——
   别让这两个状态混在一起对外解释。
2. **P2-1/P2-2 顺延到 `v0.6.0`。** 它们依赖 C4 的新字段（`confidence` 与五元组预算），
   硬插在 12-23 会和 C4 撞车；顺延后与 v0.6.0 同批，并顺手补上新的预算字段。
   风险：01-02→01-09 窗口偏紧，必要时拆成 0.6.0（可信度层）+ 0.6.1（P2）。
3. **C13 排期。** 01-中 → 01-下，排在 C11 + C12 之后（必须先有分类表与计划），需集群排队。
   按 AGENTS.md，这是明确同意后的排期，不是默认行为。

**由此产生的一条发布操作要求**：既然可信度层不随 0.5.0 发布，而它 12-11 就进 `main`，
`v0.5.0` 就不能在 12-19 直接从 `main` 打 tag——必须从 12-10 的 `v0.4.3` 切
`release/0.5.0` 分支，只 cherry-pick P1-1/P1-2。否则 `JUDGMENT_SCHEMA` 已升到 v3、
报告已有 §0.3，release 里"看不见"但实际发布了出去。这条不做，第 1 项决定就是空的。

---

## 3. 关键设计决策（附理由）

**D1 预算只对 A 类做 RSS，B 类给单边带。**
理由：泛函误差在 BDT / AZ / 2CN 之间同向（都低估 gap），三个体系"都 passed"
不构成三次独立确认。RSS 假设独立性，对共模项会把 25× 压成"±5%"。

**D2 变体之间的协议差异要显式命名，不能当 repeatability。**
`light` / `tight` 的 `protocol_sha256` 不同，它们是 **method variation**（B 类），
不是同一方法的重复测量（A 类）。C3 的实现就是这条：不同协议 → 只并列，不合成。

**D3 `margin` 是记录字段，不是判定字段。**
C4 只回填"距边界多远"，绝不影响 `passed/failed/inconclusive`。
理由：C-c。一旦让 margin 参与归约，24 条判据的历史判定全部会漂。

**D4 `confidence` 描述层级，不描述质量。**
用 `assessed / not_assessed` 而不是 `high / low`。理由：`inconclusive` 已经是质量词，
再加一个质量词会让报告出现两套互不换算的刻度。

**D5 文献的 `±` 是体系分布宽度，不是对中心值的不确定度。**
这两者性质不同：分布宽度不随采样数缩小（属物理），不确定度按 1/√N 缩小。
证据：Leary 2018 的 `log(G/G0) = −1.7 ± 0.4` 描述的是成千上万个结的电导分布；
Minhas 2026（ChemRxiv）测得**中心值本身**的 session-to-session 展开不确定度是 factor 2.4。
所以不能拿文献 `±` 当误差棒去判"DFT 与实验是否显著不同"——那会把 ×0.4 dec 的分布
误当成 ×2.4 的测量误差。正确做法：DFT 单几何值对**文献中心值**，显著性用 Minhas 的 ×2.4。
按此，BDT 的 0.2789 vs 0.011–0.020（14–25×）远超实验侧 ×2.4 → **偏差不是实验噪声**，
只能归因于泛函与锚定化学。这条直接决定 R1 的对策怎么写。

**D6 加密比 `r` 必须恒定，否则 GCI 不可用。**
Richardson 外推假设 `x(r) = x_exact + a·r^{−p}`，三档网格必须等比。
现有 `3×3 → 5×5 → 7×7` 的 `r = 1.667 / 1.4` 不恒定，observed-order `p` 会带噪声
（代码里表现为两个 `derived_order` 值差 0.07–0.14，被记为 inconsistent）。
C1 必须实现：`p` 只在 `r` 恒定（浮点容差 1e-9）时使用；否则降级为
`two_level_rect`（取最后两档、`u = a/√3`，`a = |Δ|/2`）并在输出标 `"method": "two_level_rect"`。
两者数值差约 3 倍（5.6% vs 16.7%），必须让报告读者看得出用的是哪个。

---

## 4. 风险与反例

**R1 预算会诱导"看起来很精确"的错觉。**
对策：报告 0.3 节的第一行必须是**相对实验/文献的偏差**，第二行才是数值区间。
顺序反了，读者会把"±3%" 当成"准"。

**R2 团簇尺寸不是数值轴。**
37 → 60 Au 改变的不只是精度：37 原子簇的离散能级把 E_F 钉在近简并态之间，
产生 1/spin 的假峰（T(E_F) 0.02–0.05 → 0.32/0.36），并且**翻转 E/Z 次序**。
把它当 Richardson 外推的第三档会得出错误结论。对策：预算里单列 `physical_drift`，
与数值项分开，且不参与 RSS。

**R3 参考值自己带不确定度。**
`g_in_theory_band` 的 0.03–0.40 G0 是 2005 年一条文献散布包络，不是规格限。
对策：C9 表里每个参考值必须带 `source_type ∈ {experiment, benchmark_paper, derived}`；
`derived` 项在报告里**不得**作为"与文献一致"的依据。

**R4 demo 基线漂移。**
新增字段会让 `demo-reference.json` 变化。对策：C14 的 `--check` 只接受
"新增键 + 既有键值不变"，任何既有数值改动直接 fail。

**R5 度量单位混淆（G0 动态范围 2.5 个数量级）。**
0.00132 → 0.381 G0，1% 相对门限在低端是 1.3e-5，低于求积底噪 2.0–2.5%。
对策：预算与阈值一律在对数尺度（`log10(G/G0)`）上表述，报告同时印 G0 与 log10。

---

## 5. 不做什么（scope guard）

- 不引入 GUM/不确定度相关的新依赖（`uncertainpy` 之类）；传播律手写，A 类 4–8 项足够。
- 不做全局 SA 的算法优化；C12 只出计划，C13 按该计划真跑（12-09 已批准）。
- 不改任何既有判据的 band / gate 值（那是科学裁决，不是工程任务）。
- 不在本计划内重跑任何 production 算例（C13 的 Sobol 取样是新增 run，不是重跑既有算例）。

---

## 6. 完成判据

计划完成时，以下三句话必须**在报告里各自成立且可机械检验**：

1. 每个 production 结果后面有一个合成数值区间，主导项署名，缺项标 `not_assessed`。
2. 每条闸门判据旁边有 `margin`，报告里能指出"最脆弱的那一条"。
3. 每个"不该有影响"的旋钮有一条 CI 测试；每个 `known_violation` 在 ratchet 列表里被冻结。

反自欺条款：**区间不许为 0，也不许把 Type B 混进 Type A**。
前者说明漏项，后者说明合成了不该合成的量。

---

## 附录 A 每项数值的不确定度怎么定（配方）

> 本附录是 §1 T1/T2 的算法依据。C1 的 `src/smj/uncertainty.py` 应逐行实现这里的
> 公式——"方法"字段对应一个纯函数，`richardson()` / `two_level_rect()` /
> `sensitivity()` / `repeat_std()`。表中"现有数据"一栏全部指向 `runs/` 里已有的
> 0.2.0 产物，不需要新跑集群。

### A.1 四种确定方法

| 代号 | 方法 | 适用 | 前提 |
|------|------|------|------|
| **A** | 收敛序列外推（Richardson / GCI） | 加密参数：k 点、能量窗、超胞尺寸、位移步长 | ≥ 3 档、**加密比 r 恒定**、单调收敛 |
| **B** | 两档差（矩形分布） | 任何只有两档的轴 | 只知道真值落在两档之间，**不能是单调趋近** |
| **C** | 灵敏度传递 | 能从同一份 `TE.dat` 重算的量（E_F 对齐、温度、η） | 导数可差分 |
| **D** | 重复统计 | 求积底噪、网格抖动等"同协议重跑" | 必须是真正重复，不是换方法 |

**公式（A 方法）**：

```text
p     = ln |(x3 - x2) / (x2 - x1)| / ln r        (三档时的观测阶)
x_ext = x1 + (x1 - x2) / (r^p - 1)               (外推到 r -> ∞)
GCI   = Fs * |(x1 - x2) / x1| / (r^p - 1)        (fs: 三档 1.25，两档 3)
```

**坑一（见 D6）**：现有 `3×3 → 5×5 → 7×7` 的 `r = 1.667 / 1.4` 不恒定，
观测阶 `p` 带噪声（代码里两个 `derived_order` 差 0.07–0.14，被记为 inconsistent）。
C1 必须先校验 `r` 恒定（浮点容差 1e-9，同时接受等比轴因取整产生的 `(4-1)/(2-1)=3`
这类整数比），失败则降级为 `two_level_rect`：`u = a/√3`，`a = |x1 − x2| / 2`。

**坑二**：`|Δ| = 5.6%` 是相邻两档差，不是不确定度；`GCI` 约是它的 3 倍。
两者都要印——散布是证据，GCI 是派生量。且**单调收敛时不能用对称矩形分布**
（真值只在快的一侧之外），要用 `x_ext` 一侧的外推值。

**坑三（方法 C 的等价写法）**：同一份 `TE.dat` 在 `E_F ± 10 meV` 重算，
取 `(lnG₊ − lnG₋)/20 meV` 即 `∂lnG/∂E_F`，于是 `u_G = |dlnG/dE_F| · u_EF`。
`u_EF` 取两侧各 5 meV（矩形，半宽 5 meV），即"约 10 meV 的能级对齐精度"。
这一步**零集群开销**，是 C0 的主体。

### A.2 五个输出量的配方

| 输出量 | 项 | 方法 | 现有数据 / 来源 | 代价 | 期望结果 |
|--------|----|------|-----------------|------|----------|
| **G/G0** | k 点 | A | `siesta-convergence/k-conv*/analyze`：751→905→915 传导通道 | 0 | GCI ≈ **16.7%**（若 r 恒定，否则降级） |
| | 求积步长 | A/D | `te_quadrature` 扫描：SIESTA 6 档 + TRANSIESTA dt=5e-5/2e-5 | 0 | 1.99–2.46% |
| | 能量窗 E_min | A/B | `te_window` 扫描（0.8→3.2 eV） | 0 | 有判据 `te_thermal_window_coverage`，无扫描 → 单档 |
| | **E_F 对齐** | **C** | 同一份 `TE.dat` 差分（**C0** 已实现） | **0** | 已算：2CN `dlnG/dE_F=+2.84/eV`，到文献带需 **+0.147 eV**（能隙量级 → 可解释）；BDT `−4.65/eV`，可平移区间 G∈[0.041, 1.03]，**到不了文献带** → 偏差不是对齐问题 |
| | 基组档 light/tight | B | 四臂数据（`junction_analyze/analysis-*.json`） | 0 | 相对 A=29.1% / Z=4.9%，**单边带** |
| | 团簇尺寸 37→60 Au | B | addatom 臂 vs S=1 / Z=1 臂 | 0 | T(E_F) 0.02–0.05 → 0.32/0.36，翻转 E/Z 次序；**物理漂移，进 `physical_drift`** |
| | 泛函 PBE vs HSE/杂化 | B | 本仓无计算 → 用文献散布，需另补 | 集群 | 单几何点差 4×–226×，**单边带不进 RSS** |
| **S** | E_F | C | `∂S/∂E_F`（C0 已算） | 0 | 2CN **−4136** µV/K/eV、BDT **−3371** µV/K/eV → ±10 meV 对齐误差即 ΔS≈**34–41 µV/K，与 \|S\| 同量级** |
| **k_e** | E_F | C | `∂k_e/∂E_F`（C0 已算） | 0 | 2CN 14.3、BDT −755 pW/K/eV → ±10 meV 约 0.14 / 7.5 pW/K |
| **ZT** | —— | 派生 | `(ΔZT/ZT)² = (2ΔS/S)² + (ΔG/G)² + (Δκ/κ)²` | 0 | 不做独立预算 |
| **G_ph** | η 展宽 | B | `thermal` 的 η 扫描：0.5→0.05 meV 使 G_ph 上升 **25%** | 0 | 单边带；**"换 η = 换方法"，不是数值误差** |
| | 网格步长 | A/D | `thermal` 的 6 档 | 0 | 1.99–2.46% |
| | 力常数收敛 | A | `lead_fc` 无收敛扫描 | 集群 | **not_assessed**——最贵的精确性短板 |
| | 超胞尺寸 | A/B | `thermal` 有判据 `ph_lead_cell_match` 无扫描 | 集群 | 单档 |

三条通用规则（C1 里以断言实现）：

1. **S / k_e / ZT 共用同一份 `T(E)`**，它们的数值误差项高度相关，
   不能当三个独立项做 RSS——要么合并为一个"场量"项，要么各自算但只用主项。
2. **ZT 不是独立预算**，按上面的四项传播公式推；且 ZT 的比值会抵消公共项。
3. **`physical_drift` 项一律不进 RSS**，单独成栏（R2：1/spin 高潮是假峰）。

### A.3 文献怎么报道（决定分母长什么样）

**实验侧——报的是"分布的一个特征 + 分布宽度"，估计量必须声明。**
本仓 `docs/benchmark-research-experimental.md §5.1` 已总结五种估计量（histogram 基峰、
Gaussian 峰中心、log-normal 众数、2D histogram 平均电导、最后平台电导），原文强调
"这些不是同一个估计量"，所以不同小组的 `±` 字面不可比。宽度本身也有三种尺度：

| 报道 | 尺度 | 注意 |
|------|------|------|
| `log(G/G0) = −1.7 ± 0.4`（Leary 2018） | 对数，≈ ×2.5 | 一个数量级的分布 |
| `0.004 ± 0.001 G0`（Kiguchi 2006） | 线性 | |
| `0.0064 ± 0.0004 G0`（Venkataraman 2006） | 线性 | `±` 是拟合标准误差，不是分布宽度 |
| `51 ± 5 MΩ`（Xu & Tao 2003） | 报的是电阻不是 G | 换算 |
| 只给数不给误差（Xia 2014、Miao 2022） | —— | 无法做显著性 |

**新的对照物**：[Minhas 2026, *ChemRxiv* 10.26434/chemrxiv.15010359/v2](https://doi.org/10.26434/chemrxiv.15010359/v2)
标题就是《Intermediate Precision of Single-Molecule Break-Junction Conductance:
Measurement, Uncertainty Budget, and Design Rules》，把"电导中心值本身的不确定度"
做成了指定量：七对 session 的中位数电导 **session-to-session 标准差是通常误差棒的 6.4 倍**
（factor 1.46，95% 区间 1.28–2.15），单 session 单值的展开不确定度 **factor 2.4**。
论文还预注册测试了五种去除办法，结论是都不足以消除。这给了 §0.3 一个真实的分母。

**理论侧——几乎不报。** 惯例是"单值 + SI 一句收敛性"；有的并报 ≤175 meV 与 775 meV
两套都 "slower than the experimental observation"；benchmark 论文（GW100）报 MAE。

**热电势是个例外**：文献较规范地写 `+8.7 ± 2.1 µV/K`（Reddy 2007）、
`+7.4 ± 0.5 µV/K`（Lee 2014）；[Widawsky 2012](https://arxiv.org/abs/1201.1837)
用 "most probable Seebeck coefficient"（直方图众数）并报 GS²。

**结论（对应 D5）**：上面这些 `±` 在 BDT/AZ/2CN 上是**体系分布宽度**，不随采样数缩小；
对中心值的不确定度才按 1/√N 缩小。所以对账结构只能是：

```text
DFT 单几何值  vs  文献中心值     -> 显著性用 Minhas ×2.4
DFT 多臂散布  vs  文献分布宽度    -> 只做一致性观察，不做显著性检验
```

BDT 的 0.2789 vs 0.011–0.020（14–25×）远超 ×2.4，因此 R1 的对策里第一行必须写
"相对实验偏差 14–25×，是方法误差而非噪声"，第二行才写数值区间。
