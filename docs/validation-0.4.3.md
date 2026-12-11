# smj-toolkit 0.4.3 验证记录

日期：2026-12-11　版本：0.4.3　Tag：`v0.4.3`　发布说明：
[release-0.4.3-notes.md](release-0.4.3-notes.md)

本记录区分两类证据：**发布前核对**（当天在工作树上可原地复跑）与**功能级实测**
（开发期在集群/本机跑过、引用 CHANGELOG 对应小节，发布前未重跑）。本版是补丁
版本号，但包含一项默认行为变更（`tip_direction` 默认改 `open_face`），升级注意见
发布说明。

## 1. 本版包含的内容

| 来源 | 内容 |
|---|---|
| 0.4.1 / 0.4.2（从未打 tag / 发 Release） | 判定指纹 v2 覆盖全部判定源码、24 条判据 emitter 归属、输入哈希缺口可见、FHI-aims 版本守卫、run 级互斥锁、生成式 `docs/reference.md` |
| 2026-12-10 / 12-11 提交 | `tip_direction: open_face` 成为默认（含 `sandwich`）、review 电极侧检查与 `require_two_sides`、可信度层 C0–C10、文档生成器修复 |
| 本发布提交 | 版本号三处同步、CHANGELOG 归档、发布说明与验证记录 |

## 2. 发布前核对（2026-12-11，工作树）

| 检查项 | 命令 | 结果 |
|---|---|---|
| 版本号一致 | `pyproject.toml` / `src/smj/__init__.py` / `docs/reference.md` | 三处均为 `0.4.3`；`test_version_reads_pyproject_and_matches_package` 断言前两者相等 |
| 机器生成文档 | `python scripts/gen_docs.py --check` | 与代码一致（458 行；`## 0. 版本` 为 `0.4.3`） |
| 内核台账 | `python scripts/gen_junction_provenance.py --check` | 40 个文件一致（`repo_commit` 不参与比对） |
| demo 基线 | `python scripts/gen_demo_reference.py --check` | 4 份谱一致，最大相对偏差 `0.00e+00` |
| 验证数据入库副本 | `python scripts/export_validation_data.py --check` | 222 个文件与 `MANIFEST.json` 一致 |
| 全量测试 | `python -m pytest -q` | **1437 passed / 10 skipped / 2 deselected**（69.33 s，Windows，Python 3.12.10） |
| 构建 | `python scripts/build_wheel.py --check --sdist` | wheel 与 sdist 构建成功，RECORD 自检 139 条通过 |
| 安装冒烟 | 独立 venv + `pip install --no-deps dist/smj_toolkit-0.4.3-py3-none-any.whl` | `smj --version` → `smj 0.4.3`；`smj verify` 七项全 `ok`；`smj verify --metamorphic` → `k_mesh_steps_decay` passed，另两条 `not_assessed`（SKIP） |
| CI | run [48763145525](https://github.com/whao816/smj-toolkit/actions/runs/48763145525)（commit ff68323） | **12 个作业全绿**：Ubuntu 3.10–3.14 与 Windows 3.12–3.14 的 pytest 矩阵、demo 谱基线、内核台账、机器生成文档、wheel 构建（含安装冒烟） |

说明：

- 安装冒烟没有走完整依赖解析——本机 `pip install` 访问 PyPI 时 TLS 中断
  （`SSL: UNEXPECTED_EOF_WHILE_READING`），所以 venv 用 `--system-site-packages`
  共享本机的 PyYAML 6.0.3 / numpy 2.5.1，只验证 wheel 内容与入口。干净环境的
  依赖安装由 CI 的 wheel 作业覆盖。
- CI 的 12 作业对应 ff68323；发布提交只改版本号与文档（`docs/reference.md`
  的版本行、CHANGELOG、README 安装示例、docs 索引与两份发布文档），同一套测试
  在本地已按发布提交的树跑过；推送后 CI 会在发布提交上重跑矩阵。

## 3. 功能级证据（开发期实测，引用）

以下数字来自开发期实际运行，记录在 CHANGELOG 的 0.4.3 各小节；**本版发布前未
重跑**，这里只做汇总与出处标注。

| 项 | 证据 | 出处 |
|---|---|---|
| tip 放置 `open_face` | M0-syn / m0-anti 两锚都判不出开口面（甲基偏出平面 0.06/0.16 Å，3.3%/8.9% < 15%），逐锚回退 `axis`，放置与旧行为一致；syn 的同侧（17.7°）是弛豫的对称结果，anti 异侧（180.0°）不变；O-Me 判出两锚同向 −z，才真正走开口面放置 | CHANGELOG「tip 贴装方向：open_face 成为默认（2026-12-10）」 |
| `sandwich` | M0-syn 两 tip 落在 ±z 两侧、Au–S 2.35 Å、最近非锚原子 2.6/2.8 Å | 同上 |
| review 电极侧 | m0-syn 同侧（`contact_same_side` 17.6°、`electrode_same_side` Δz +9.6/+9.7 Å）、m0-syn-sw 两侧（144.3°、+9.4/−9.2 Å）、m0-anti 两侧（180.0°、−9.0/+9.0 Å）；三份 status 仍 `passed`、errors 0 | CHANGELOG「review 增加电极侧检查（2026-12-11）」 |
| `require_two_sides` | m0-syn（同侧）→ `blocked`、errors 1；m0-anti（两侧）→ `passed`、errors 0 | 同上 |
| C0 E_F 灵敏度 | BDT 反解的可达区间下限约 0.041 G0，推到合法边界也到不了文献的 0.011–0.020 | CHANGELOG「E_F 灵敏度诊断（C0）」 |
| C1 不确定度预算 | 三体系 A 类几乎全部来自 E_F 对齐：0.0124 / 0.0202 / 0.0322 dex；`k_points`、`siesta_quadrature` 全缺数据，显式 `not_assessed`；1% 收敛门限已低于不确定度地板 | CHANGELOG「不确定度预算（C1）」 |
| C7 蜕变关系 | `k_mesh_steps_decay`：bpy-siesta-flat → bpy-k5（+22.85%）→ bpy-k5-tb7（+5.65%），衰减约 4 倍 | CHANGELOG「蜕变关系（C7–C8）」；`metamorphic/dataset.yaml` |
| C9 基准锚点 | BDT 对 Strange 2008 PBE 是 ×1.16，对实验是 ×13.9～×25.4；2CN 的 Miao 2022 标 `comparable=False` 不参与比值 | CHANGELOG「基准锚点表与评估层级（C9–C10）」 |
| 文档生成器 | 修复前 `main` 上 `test_reference_md_matches_code` 红（1430 passed / 1 failed），py3.10/3.11 的 pytest 作业被拖红；修复后 1437 passed，CI 全绿 | CHANGELOG「文档生成器补齐 tip_direction 的合法取值（2026-12-11）」 |

## 4. 未验证边界

- **本版没有新跑集群计算**：tip 放置、review 电极侧、C0/C1 的数字都是开发期
  run（2026-12-10/11）的结果，发布前未复跑；需要重新确认时按 §5 的命令重跑对应
  run，而不是把本记录当成本次新证据。
- transiesta 后端（`siesta/report.py`）尚未接报告 §0.3 不确定度。
- C1 仍有两条 A 类轴缺成对 run（`k_points`、`siesta_quadrature`），u_A 是下限；
  补这两条要重算，不在本版范围。
- 开壳层判据族未校准（`multiplicity>1` 一律 `inconclusive`）；热导只到简谐，
  `ZT_total` 不可得；SIESTA 侧 FDF 未启用色散；bpy 横向 k 未收敛；接触矩阵只完成
  flat 一支（0.4.0 记录，本版未变）。
- **方法文档未重建**：`python scripts/check_method_doc.py` 在本机报漂移
  （committed MD 33,054 B vs rebuilt 34,563 B；DOCX 的 `word/document.xml` 不同）。
  原因不是代码改动：方法/内核设置未变，而是本机 `runs/` 已有 63 条完成 run，而
  文档正文与附录对应 59 条快照（正文里的 59 条计数是硬编码）。此时重建会把
  "59 条"的正文和 63 行的表格混在一起，故本版不重建文档、不动 docx/md。
  `runs/` 不入库（`.gitignore:10`），CI 也不跑该检查，因此不影响发布门禁。

## 5. 复现命令

```bash
# 生成物与台账
python scripts/gen_docs.py --check
python scripts/gen_junction_provenance.py --check
python scripts/gen_demo_reference.py --check
python scripts/export_validation_data.py --check

# 全量测试与构建
python -m pytest -q
python scripts/build_wheel.py --check --sdist

# 安装冒烟（本机无 PyPI 时用共享依赖的 venv）
python -m venv --system-site-packages .tmp/venv-smoke
.tmp/venv-smoke/Scripts/python.exe -m pip install --no-deps dist/smj_toolkit-0.4.3-py3-none-any.whl
.tmp/venv-smoke/Scripts/smj.exe --version
.tmp/venv-smoke/Scripts/smj.exe verify
.tmp/venv-smoke/Scripts/smj.exe verify --metamorphic
```

## 6. 发布步骤

1. 提交 `release: 0.4.3 …`，推送 `main`，等 CI 在发布提交上全绿（门禁：
   CI 未绿不得发布）。
2. 打 annotated tag `v0.4.3` 并推送。
3. `gh release create v0.4.3`，标题 `smj-toolkit 0.4.3`，正文用
   `docs/release-0.4.3-notes.md`，附件为 `dist/smj_toolkit-0.4.3-py3-none-any.whl`
   与 `dist/smj_toolkit-0.4.3.tar.gz`。
4. 核对 Release 附件大小与 sha256（哈希在发布后核对，不写入随 sdist 分发的
   文档——那会构成自指）。
