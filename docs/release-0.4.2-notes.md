# smj-toolkit 0.4.2 发布说明

> 本页为 **2026-12-11 补建的历史记录**，不是当时的发布产物。tag `v0.4.2` 指向
> `8394146`（2026-12-09，「release: 0.4.2 可信度修复与测试工程化」）。该版本
> 从未正式发布：没有构建产物，且这个提交本身不通过 CI。要使用 0.4.x，请用
> `v0.4.3`。

## 验证状态（2026-12-11 复核）

推 tag 触发了 CI（`.github/workflows/ci.yml` 对 `v*` tag 生效），run
[48780623037](https://github.com/whao816/smj-toolkit/actions/runs/48780623037)
失败，12 个作业中 9 个 pytest 作业与 kernel provenance 作业为红，构建作业被跳过：

- `plot` 子命令在该树上不可用：`src/smj/cli.py` 在 `8394146` 已
  `from .plotting import plot_te_compare`，但 `src/smj/plotting.py` 要到
  `7f71da5`（2026-12-10）才提供该函数，7 个 `tests/test_plotting.py` 用例
  因此失败；
- `PROVENANCE.json` 与内核文件 sha256 不一致（`python
  scripts/gen_junction_provenance.py --check` 报「PROVENANCE.json 与磁盘内容
  不一致」）；
- 本机复跑该提交：`1323 passed, 7 failed, 10 skipped, 2 deselected`。

结论：`8394146` 是 0.4.1 与 0.4.2 合批后的半成品快照，不能当作可安装版本。
本页因此**不提供 wheel/sdist 附件**。

## 亮点（0.4.2 的实际改动）

- 判定指纹改为覆盖全部会改变结论的源码（`verdict.py`、`checks.py`、
  `siesta/report.py` 与 `junction/*.py`），`JUDGMENT_SCHEMA` 升到
  `smj.judgment.v2`；
- 24 条判据显式标注发射器（`run_criteria` / `validate` / `stage_collect` /
  `manual`），`lint_registry()` 校验归属，报告单列「未自动判定」；
- 输入哈希缺口（缺失 / 超限 / 不可读）不再静默，写入
  `inputs_hash_missing` 并进报告与 `manifest.json`；
- FHI-aims 版本守卫：非已验证版本（白名单 `221103`）给告警并记
  `marker_compatibility=unverified`；
- 故障注入回归：截断 `aims.out`、越界表面索引不再崩溃；
- 热导链与 B 链（SIESTA）日志的坏输入一律 fail-closed；
- 测试夹具统一：`workdir` 改绝对路径、`bash_exe` 探活（Git bash 不可用时
  脚本类测试 skip 而不是失败）。

## 升级注意

- 指纹 v2：升级后第一次 `smj report` 会把旧报告重写一次（一次性）；旧 run
  会因 `judgment.sha256` 不匹配被强制重新判定。
- 新配置 `provenance.max_hash_bytes`（默认 128 MiB，最小 1 MiB）。
- 该树 `smj plot` 不可用，需要画 T(E) 请用 `v0.4.3`。

## 已知限制

- 0.4.1 没有独立提交，其改动与 0.4.2 落在同一提交（见 CHANGELOG 0.4.1 补记）；
- 本页无产物（见「验证状态」）。

## 安装

本页不提供安装包；请使用 `v0.4.3`：

```bash
python -m pip install https://github.com/whao816/smj-toolkit/releases/download/v0.4.3/smj_toolkit-0.4.3-py3-none-any.whl
```

## 附件

无（见「验证状态」）。
