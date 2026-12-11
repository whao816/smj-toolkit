# smj-toolkit 0.4.3 发布说明

> GitHub Release 正文草稿：标题 `smj-toolkit 0.4.3`，Tag `v0.4.3`。
> 附件为 `dist/` 下的 wheel 与 sdist（文件名见文末）。
> 本文件随 sdist 分发，因此不写入自身构建产物的 sha256——哈希由发布者在构建后核对。
>
> 0.4.1 与 0.4.2 两段记录从未打 tag / 发 Release，其内容一并包含在本版。

## 亮点

- **接触放置默认改为开口面**（`electrode.tip_direction: open_face`，**行为变更**）。
  逐锚把 tip 放在锚原子烷基取代基（S–CH3 的甲基碳）的反面，即锚原子真正开口的
  一侧；判不出（无烷基 / 取代基躺在核心平面里 / 非平面）的锚**逐锚回退** `axis`。
  `axis`（旧默认）与 `lone_pair` 行为不变，新增 `sandwich`（两 tip 沿分子核心平面
  法向 ±n 分放，用于显式构造两侧/垂直结起始几何）。
  为什么改：旧 `axis` 把两枚 tip 沿锚–锚连线外推，S–CH3 体系里这条线几乎穿过甲基；
  tip 弛豫后金团簇会被推到甲基反面、甚至两枚 tip 落到分子同一侧（M0-syn / O-Me
  实测），G/S 不再是"两侧夹心结"的量。M0 的甲基偏出平面只有 0.06/0.16 Å
  （3.3%/8.9% < 15% 阈值），两锚都回退 `axis`，放置与旧行为一致；只有甲基明显
  偏向一侧的体系（如 O-Me，判出两锚同向 −z）才真正走开口面放置。
- **接触几何事实进入 review**：`aims_tip_relax.collect` 记录 `contact_sides` /
  `same_face` / `conformer_changed`；`smj review` 对同侧几何报 `contact_same_side`
  warning、异侧报 `contact_two_sides` info——只作为器件几何事实，**不改机械判据**。
- **review 增加电极侧检查**：`_electrode_sides_report` 按两侧电极团簇质心相对分子
  质心的 **z 位移**判方位（不用两质心夹角：横向错开时夹角虚大，m0-syn 实测 79.4°
  会把同侧误判成 unclear）。实测三份 junction：m0-syn 同侧（Δz +9.6/+9.7 Å）、
  m0-syn-sw 两侧（+9.4/−9.2 Å）、m0-anti 两侧（−9.0/+9.0 Å）。新增开关
  `review.require_two_sides`（默认 false）：打开后同侧/判不出（|Δz|<1 Å 或缺电极
  索引）记 `error`、review 判 `blocked`。
- **可信度层 C0–C10**：
  - **C0 `smj analyze --fermi-sensitivity`**：同一份 `TE.dat` 上把费米能平移
    ±10 meV 重算 G 与 S/κe，给出 `dlnG_dEf_per_eV` 等导数与目标电导反解，
    按量级做方向性归因（≤0.05 eV 对齐 / 0.05–0.30 eV PBE 能隙 / >0.30 eV 接触
    几何）。零集群成本；采样不足报 `underresolved` 拒绝反解；**不写判据字段、
    不改 verdict**。BDT 的可达区间下限约 0.041 G0，即使推到合法边界也到不了文献
    的 0.011–0.020，说明该偏差不是费米能对齐问题。
  - **C1 `smj budget`**：把一次结果拆成 A 类可 RSS 与 B 类单边带两栏，两栏之间
    **不做任何算术合并**；`richardson()/gci()` 带加密比前置校验，不满足就降级；
    缺数据的轴显式 `not_assessed`（不写 0）。三体系实测只有 3 个 A 项有数，
    A 类不确定度几乎全部来自 E_F 对齐（0.0124 / 0.0202 / 0.0322 dex），当前 1%
    收敛门限已低于这条不确定度地板。
  - **C2 报告 §0.3**：两栏并列 + 主导项份额 + `not_assessed` 清单，并写明
    "缺项意味着 u_A 是下限"；预算文件缺失时显式说明"不等于不确定度为 0"。
  - **C4–C6 判据余量**：每条判据带 `margin` / `relative` / 侧别，无口径/无数值
    各报显式状态；`physics_verdict()` 增 `nearest_flip` 与 `margin_summary`，
    报告 §0.1 增"最脆弱闸门"一行。`JUDGMENT_SCHEMA` → `smj.judgment.v3`
    （只追加字段，判定归约一字未改）。
  - **C7–C8 蜕变关系**：关系登记表 + 评测器（`invariance` / `bounded_change` /
    `known_violation`），`smj verify --metamorphic` 只读已有产物。首批登记三条：
    `k_mesh_steps_decay` 当前通过（+22.85% → +5.65%，衰减约 4 倍）；
    `cluster_size_invariance` 登记为 `known_violation`（ratchet 冻结，只减不增）；
    本机无成对 run 的关系一律 `not_assessed`，不静默跳过。
  - **C9 基准锚点**：`smj benchmark <run>` 把文献表转成机器可读锚点，计算与实验
    双列并排（BDT 对 Strange 2008 PBE 是 ×1.16，对实验是 ×13.9～×25.4），
    "名字相同、体系不同"的实验值标 `comparable=False` 不参与比值。
  - **C10 评估层级**：`numerical` / `physical` / `external` 三层，取值只有
    `assessed` / `not_assessed`——描述"查到了哪一层"，不描述"好不好"。
- **文档生成器恢复与代码一致**：`electrode.tip_direction` 的合法取值改由
  `TIP_DIRECTIONS` 常量生成；「必填」标注改按 `nargs` 语义判断（位置参数
  `nargs="*"` 在 3.10/3.11 被 `argparse` 标成 required=True、3.12 起才是 False），
  现在 Python 3.10–3.14 生成同一份 `reference.md`。此前 `main` 上
  `test_reference_md_matches_code` 一直红（1430 passed / 1 failed），所有 pytest
  矩阵作业被它拖红；修复后 **1437 passed**。

## 验证

- 全量测试：**1437 passed / 10 skipped / 2 deselected**（Windows，Python 3.12.10，
  工作树）。
- CI（run 48763145525）：**12 个作业全绿**——Ubuntu 3.10–3.14 与 Windows 3.12–3.14
  的 pytest 矩阵、demo 谱基线、内核台账、机器生成文档、wheel/sdist 构建与安装冒烟。
- 生成物核对：`gen_docs.py --check` 一致；`gen_junction_provenance.py --check`
  一致（40 个文件）；`gen_demo_reference.py --check` 一致（4 份谱，最大相对偏差
  0.00e+00）；`export_validation_data.py --check` 一致（222 文件）。
- 发布包：`python scripts/build_wheel.py --check --sdist` 通过（RECORD 自检 139 条）；
  CI 的 wheel 作业在干净环境安装并冒烟；本机另建独立 venv 安装同一 wheel
  （`--no-deps`，依赖共享本机 site-packages——本机 pip 访问 PyPI 时 TLS 中断），
  `smj --version` → `smj 0.4.3`，`smj verify` 七项全 ok。
- `smj verify --metamorphic`：`k_mesh_steps_decay` passed（+22.85% → +5.65%）；
  另两条当前数据集没有成对 run，报 `not_assessed`（单列 SKIP，不算失败）。
- 功能级证据来自开发期实测（**本版未新跑集群计算**）：tip 放置（M0-syn /
  m0-anti / O-Me）、review 电极侧（三份 junction）、C1 预算（三体系）、C7 k 网格
  蜕变、C9 基准锚点；逐条见 CHANGELOG 各节与 `docs/validation-0.4.3.md`。

## 升级注意

- **行为变更**：`electrode.tip_direction` 默认从 `axis` 改为 `open_face`。旧 run 的
  `run_spec.json` 记 `tip_direction: axis`，按当前默认复核会判 `provenance_drift`；
  要按原口径复核，在 run 的 `smj.yaml` 显式写 `tip_direction: axis`。`axis` /
  `lone_pair` 行为不变，`sandwich` 为新增。
- `smj review` 只新增 warning/info 事实与可选闸门（`require_two_sides` 默认关闭），
  不改既有机械判据与 `physics_verdict`。
- 可信度层产物（`fermi-sensitivity.json`、`uncertainty.json`）**不写判据字段、
  不改 verdict**；`JUDGMENT_SCHEMA` 升到 `smj.judgment.v3`（只追加字段），升级后
  首次 `smj report` 会按新 schema 重算一次。
- 0.4.1 / 0.4.2 从未打 tag / 发 Release，其内容（判定指纹 v2、判据 emitter 归属、
  输入哈希缺口、FHI-aims 版本守卫、run 级互斥锁、生成式 `reference.md`）一并包含
  在本版 changelog 的 0.4.1 / 0.4.2 两节。

## 已知限制

- transiesta 后端（`siesta/report.py`）尚未接报告 §0.3 不确定度。
- C1 只有 3 个 A 项有数，`k_points` / `siesta_quadrature` 仍缺成对 run
  （`not_assessed`），u_A 是下限；补这些 run 需重算，不并入本版。
- 开壳层判据族未校准（`multiplicity>1` 一律 `inconclusive`）；热导只到简谐，
  `ZT_total` 不可得。
- SIESTA 侧 FDF 未启用色散；bpy 横向 k 未收敛；接触矩阵只完成 flat 一支
  （0.4.0 记录，本版未变）。
- 方法文档（`AutoSMJ_DFT方法说明_v1.2.docx/md`）本版未重建：方法设置未变，文档
  仍对应 59-run 快照；本地 `check_method_doc.py` 会因本机 `runs/` 新增 4 条而报
  漂移，属环境差异（`runs/` 不入库，CI 不跑该检查）。

## 安装

```bash
python -m pip install smj_toolkit-0.4.3-py3-none-any.whl
smj --version   # smj 0.4.3
smj verify      # 七项自检
```

## 附件

| 文件 |
|---|
| `smj_toolkit-0.4.3-py3-none-any.whl` |
| `smj_toolkit-0.4.3.tar.gz` |

大小与 sha256 由发布者在构建后核对。本文件随 sdist 分发，因此不写入 sdist 自身的
字节数与哈希——那会构成自指。

CI（`.github/workflows/ci.yml`）在 Ubuntu 3.10–3.14 与 Windows 3.12–3.14 上跑
pytest，并做 wheel/sdist 构建与安装冒烟；**CI 未绿不得发布**。
