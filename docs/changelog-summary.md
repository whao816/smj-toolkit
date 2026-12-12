# smj-toolkit 开发历史简表

## 版本一览

| 版本                    | 日期         | 主题          |
| --------------------- | ---------- | ----------- |
| 0.5.0-dev（未发布）        | 2026-12-12 | 验证边界与判据诚实化 |
| 0.4.3                 | 2026-12-11 | 接触放置与可信度   |
| 0.4.2                 | 2026-12-09 | 可信度强化       |
| 0.4.1                 | 2026-12-08 | 工程化强化       |
| 0.4.0                 | 2026-11-30 | SIESTA 扩展   |
| 0.3.0                 | 2026-11-29 | 3.0版本定版     |
| 0.3.0rc1              | 2026-11-28 | SIESTA 输运后端 |
| 0.2.2rc2              | 2026-11-23 | 自旋与热导       |
| 0.2.2rc1              | 2026-11-20 | 复核与内核       |
| 0.2.1rc1              | 2026-11-18 | 绘图与工具       |
| 0.2.0                 | 2026-11-15 | 三体系版本       |
| 0.2.0rc1              | 2026-11-14 | 发布工程        |
| 0.1.2 / 0.1.1 / 0.1.0 | 2026-11-11 | 起步          |

## 逐版要点

### 未发布（0.5.0-dev）— 2026-12-12｜验证边界与判据诚实化

- P1-1：新增 `smj electrode-compare FINITE SEMI`（只读），对比有限簇与半无限
  电极的协议与 E_F 处 G/G0；背板/几何/锚定不一致时自动降为“仅定性”，`--strict`
  在仅定性时退出码 1。首个对照：bpy 同一几何 1.159e-3 → 2.229e-3（+0.284 dex）。
- P0-2：`te_thermal_window_coverage`、`te_fermi_quadrature`、`k_e_zt_order` 由
  physical 改归 **engineering**（数值约定/非负一致性，无可引 DOI，不编造来源）；
  `KNOWN_GAPS` 清零（24 条判据：physical 11、engineering 13）。历史 run 的
  `physics_verdict` 重渲染时不再把这三条计入物理失败；未过仍按 missing 归约
  inconclusive，不写成否证 H0。
- P0-3：§0.3 不确定度渲染抽到 `smj.uncertainty_report`，TranSIESTA 报告同样输出
  A/B 两栏；缺 `uncertainty.json` 时显式写“未做预算”。`docs/verified-systems.md`
  新增“有限簇 vs 半无限”与“验证边界”表。

### 0.4.3 — 2026-12-11｜接触放置与可信度

- `electrode.tip_direction` 默认改为 `open_face`（按锚开口面逐锚放置，判不出回退
  `axis`），新增 `sandwich`；同侧/异面与构象翻转由 `aims_tip_relax.collect` 记录。
- `smj review` 新增 `electrode_same_side` / `electrode_two_sides`（按电极团簇质心
  的 z 位移判方位，不用质心夹角）与 `review.require_two_sides` 闸门。
- 可信度层 C0–C10：`smj analyze --fermi-sensitivity`、`smj budget`（A 类 RSS 与
  B 类单边带两栏、永不合并）、报告 §0.3、判据 `margin`/`nearest_flip`、蜕变关系、
  `smj benchmark` 双列锚点、`confidence` 三层；`JUDGMENT_SCHEMA` 升 `smj.judgment.v3`。
- 文档生成器：`tip_direction` 合法取值由 `TIP_DIRECTIONS` 常量生成；必填标注按
  `nargs` 语义判，3.10–3.14 生成同一份 `reference.md`。

### 0.4.2 — 2026-12-09｜判定可信度

- 判定指纹改为覆盖全部判定源码（`verdict.py`、`checks.py`、`siesta/report.py`、  
  `junction/*.py`），`JUDGMENT_SCHEMA` 升为 `smj.judgment.v2`。
- 24 条判据新增 `emitter` 归属（run_criteria 9 / validate 13 / stage_collect 1 / manual 1），  
  报告单列"需人工评估 / 阶段闸门把关 / 本次未自动判定"。
- `provenance.max_hash_bytes`（默认 128 MiB）；缺失、超限、不可读的输入记入  
  `inputs_hash_missing`，不再静默。
- FHI-aims 版本守卫（已验证白名单 `221103`）；故障注入与热导/SIESTA 日志解析边界回归。

### 0.4.1 — 2026-12-08｜工程化

- run 级互斥锁 `<run>/.smj.lock`（只锁第 0 字节，持有者信息从偏移 1 起）。
- 由代码生成 `docs/reference.md`（子命令、配置默认值、阶段、24 条判据），  
  `gen_docs.py --check` 进 CI；契约测试锁定 23 个顶层子命令。
- `electrode_build` 结果新增每侧金原子实际数 `au_per_side`。

### 0.4.0 — 2026-11-30｜SIESTA 扩展

- 新增 `smj contacts plan|compare`（接触构型矩阵，只写计划；compare 不给"最优接触"结论）。
- 新增可选阶段 `molecule_dscf`（气相垂直 ΔSCF IP/EA，`siesta.dscf.enabled`，默认关闭）。
- ΔSCF v2 修正 Makov–Payne 口径：SIESTA 已把 `Emadel` 加进总能，  
  `ip/ea/u` 直接由日志总能相减；未修正口径只作诊断。
- 真实 5.4.2 实测修正：contacts 位点归一化、无协议 run 不误标 `protocol-differs`、  
  Windows 上 state.json 原子替换重试。

### 0.3.0 — 2026-11-29｜3.0版本定版

- 与 0.3.0rc1 代码完全一致；补发布记录、验证记录与"已知限制"汇总。
- 已知限制：SIESTA 路线未启用色散、bpy 横向 k 未收敛、声子只到简谐、  
  开壳层判据族未校准。

### 0.3.0rc1 — 2026-11-28｜SIESTA 输运后端

- 新增 `transport.backend: transiesta` 六阶段零偏压路线：  
  `molecule_opt → siesta_electrode → siesta_junction_relax → transiesta_scf →
  tbtrans_te → junction_analyze`。
- 电极/几何/SCF 复用（`reuse_relax_from`、`reuse_scf_from`）、Mulliken 屏蔽、  
  `smj siesta-kconv` 横向 k 收敛判定。
- lead 层序修正（nap-sh `G_ph` 15.9264 → 13.7166 pW/K）；截断轴改面内最小像；  
  主层厚度旧结论撤回。
- 热导环境清单、`thermal-compare`、`--sensitivity`、数组作业 `--retry`。
- 修复 wheel 元数据缺 `[siesta]` extra；TE.dat 通道校验；`fixed_spin_moment` 缺省 `null`。
- Linux 全量测试 1067 passed / 2 skipped（当时快照）。

### 0.2.2rc2 — 2026-11-23｜自旋与热导

- 自由基支线 A–D + S8：Hirshfeld 自旋分区、自旋分辨 Seebeck 与分通道判据、  
  破缺对称局部证据、开壳层协议自检、`smj spin`。
- 三轮复审修复（判定链指纹、run_spec 执行面哈希、CLI 契约、打包）。
- light/tight 与 vdW 开关整链验证记录、方法说明 v1.2 入库；验证数据  
  `docs/validation-data/`（222 文件 / 1,091,736 B）。
- 热导（声子）M1–M5：四阶段链、10 条判据、`thermal.json`、`smj thermal`。

### 0.2.2rc1 — 2026-11-20｜复核与内核

- 结级自旋接线（`fixed_spin_moment`/`initial_moments`）、开壳层 α/β 双通道。
- 开壳层第一手证据：⟨S²⟩ 解析、`Stable=Opt`、BS 局部磁矩。
- 分组 PDOS（`smj pdos`）与收敛扫描（`scan_convergence.py`）。
- 输运轴改由电极质心定向；R1–R13 复核修复；"无适用闸门"不再判通过。
- junction 内核改由本仓维护（A 方案，`PROVENANCE.json`），`sync_core.py` 退役。

### 0.2.1rc1 — 2026-11-18｜绘图与工具

- T(E) 纵轴对数（`T_LOG_FLOOR=1e-12`）；`electrode.tip_direction: axis|lone_pair`。
- 统一绘图库 `src/smj/plotting.py` + `docs/plot_style.md`；T(E) 自旋分辨自适应版式。
- 结构归档 `saved_structures/`；引擎插件层；运行范围策略（默认不跑 pinned 对照）。

### 0.2.0 — 2026-11-15｜三体系版本

- BDT / 薁 / 2CN 三体系真实集群全链，工程判定通过、物理判定 inconclusive。
- `molecule_opt` 闸门（收敛/几何/SCF/奇偶/构象）；判据族 BDT/BPY。
- `smj variants`（thiolate/aucap）、`smj conformers`、`smj ensemble`（构象系综）。
- 能量窗改 eV 相对 E_F；任意元素锚定与去质子三态。

### 0.2.0rc1 — 2026-11-14｜发布工程

- MIT LICENSE；GitHub Actions CI（Ubuntu 3.10–3.14 / Windows 3.12–3.14）；
- 可复现 wheel/sdist（固定时间戳、RECORD 自检）、干净 venv 安装冒烟。
- `transport.energy_window` 默认改围绕 Au E_F 的小窗；库电极参数化。

### 0.1.2 / 0.1.1 / 0.1.0 — 2026-11-11｜起步

- 0.1.2：库电极（`electrodes.library`）+ 背层固定弛豫（`au_relax`，主链可选）。
- 0.1.1：独立 wheel、`smj verify` 安装自检、内核本地补丁（F1/F2/F4）。
- 0.1.0：首个独立包——六阶段编排、状态机、Slurm/SSH 传输层、Landauer 后处理。

## 核实记录（2026-12-09）

已对代码/测试/生成物复核（可原地复跑项）：

- `JUDGMENT_SCHEMA="smj.judgment.v2"`；24 条判据，emitter 分布 13/9/1/1。
- `KNOWN_AIMS_VERSIONS=['221103']`；`max_hash_bytes` 默认 128 MiB，原因三态齐全。
- 23 个顶层子命令（`docs/reference.md` 生成物）；`gen_docs.py --check` 通过。
- `smj.lock` 只锁第 0 字节；`au_per_side` 存在；ΔSCF schema `smj.siesta-dscf.v2`。
- 全量测试（Windows，工作树）：1337 passed / 10 skipped / 2 deselected。
- `docs/validation-data/MANIFEST.json`：222 文件 / 1,091,736 B（与记录一致）。
- 8 个 tag 与 CHANGELOG 日期一致。
