# 与上游 AgenticDFT 的关系

本仓（`smj-toolkit`）是 AgenticDFT 主仓 SMJ 链的独立打包。维护这条关系时只需记住：
**内核由本仓维护，契约是结果，不是逐字节同步。**

- **本仓自维护内核**：`src/smj/junction/`（含模板）自 0.2.2 起由本仓直接维护，源自
  `agenticdft/agenticdft/tools/junction/`，来源与本地变更史记在
  `src/smj/junction/PROVENANCE.json`，**不再与上游逐字节同步**：`scripts/sync_core.py`
  已退役，不要再用它覆盖内核文件。
- **唯一的一致性契约是结果**：`demo/demo-reference.json` 记录 4 份示例谱的 G/G0、S、κe、
  ZT 与峰位；`gen_demo_reference.py --check` 与 `tests/test_demo_regression.py` 守住数值。
  与主仓对同一 TE.dat 的结果分叉时用 `python scripts/crosscheck_agenticdft.py <TE.dat>`
  对账（可选、不进 CI）。
- **台账**：`PROVENANCE.json` 的 `files` 是内核文件 sha256（改过内核必须重跑
  `python scripts/gen_junction_provenance.py`，否则 `smj verify`/CI 报哈希过期）；
  `local_patches` 记录历史本地变更（id / commit / files / what / why / tests）；`repo_commit`
  是生成时所在提交，**不参与**校验。
- 主仓的 VASP 运行根（`agenticdft/work/`）与本包无关；本包 run 产物落在
  `run.dir/run.name/`（默认 `./<name>/`），不写主仓 `results.db`。

## 常用维护命令

```bash
python scripts/gen_junction_provenance.py --check   # PROVENANCE.json 的 sha256 台账
python scripts/gen_demo_reference.py --check        # demo 数值基线（CI 同款）
python scripts/crosscheck_agenticdft.py <TE.dat>    # 与主仓对账（可选）
```
