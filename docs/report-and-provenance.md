# 报告、判定与运行溯源

本页是 `README.md` §9 的细节补充：判定语义、连接核对闸门、`run_spec.json` 溯源与收敛扫描。

## 判定与连接核对

- `smj report` 默认算物理判据并写进 `manifest.verdict`；缺 `TE.dat` 时登记 `te_present`
  （engineering/error）且结论是 `inconclusive`（**证据缺失 ≠ 通过，也不等于否证 H0**）。
- **默认自动**：`review.auto_connection_check: true` 时 `electrode_build` 收集完成即由管线
  自动跑表面审计并登记（`who="auto"`）；审计不通过时**拒绝登记**，`smj review` 仍 `blocked`。
- **闸门**：`review.connection_check: true`（默认）→ 没有有效记录（缺文件或指纹与当前
  `geometry.in` 不一致）时 `smj review` 直接 `blocked`；人工复看后 `smj review --approve
  --who <名字>` 覆盖（图在 `connection_check_viz.png`，审计在 `connection_check_audit.json`）。
  想恢复「必须人工签」：设 `auto_connection_check: false`。
- **临时开关**：`--no-connection-check` / `--connection-check` 只作用于当次调用，不写回
  配置、不进协议哈希。旧名（`require_a2` / `a2_deviation` / `surface_check*` 等）仍被接受，
  加载时提示改名；旧文件名仍可读。
- **复核门**：`run_spec.json` 记录协议指纹；协议漂移默认拒绝，确认重绑才 `--force`（旧快照
  存 `run_spec.previous.json`）。两个例外不改物理参数：只差 `molecule.family` 记
  `provenance_family_relabel`；只差协议 schema 形状记 `provenance_schema_evolved` warning。
  分子几何内容按 `run_spec.json` 的 `molecule.sha256` 比对，坐标一改即 `provenance_drift`。

## 运行溯源

- 第一次 `prepare` 在 run 根写 `run_spec.json`：完整解析配置、分子与电极库 sha256、
  `protocol_sha256`（只覆盖会改变物理结果的子集）、SMJ/Python 版本、git commit/dirty、
  软件路径与本地可读二进制的 sha256。
- `state.json` 每阶段记录 `inputs_sha256` / `outputs_sha256` / `parent_stage` /
  `parent_fingerprint`；`aims_scf`、`aitranss_te` 在 `prepare` 时校验上游 `geometry.in` 与
  电极 metadata 的 `surface_fingerprint`，不一致直接 `StageBlocked`。
- `manifest.json` 带 `run_spec` 与 `provenance`；旧 run 无 `run_spec.json` 时可用当前配置
  重建，但标记 `reconstructed: true` 并告警。

## 收敛扫描

`scripts/scan_convergence.py` 把「改一个参数重跑一遍」变成可复现矩阵，默认只写计划：

```bash
python scripts/scan_convergence.py plan smj.yaml \
    --axis electrode.nlayers=3,4,5 --out scan/
python scripts/scan_convergence.py run scan/scan.json --yes   # 必须 --yes
python scripts/scan_convergence.py compare scan/scan.json --tolerance 0.05
```

轴键先按 `smj.config` 校验；`compare` 读各变体 `junction_analyze/results.json`，沿轴比较
相邻两档的 S / log10 G / ZT / k_e，多轴时只配对「其余轴相同」的行；缺结果记 `incomplete`，
**不把缺结果当 0**。展宽 σ 属分析侧参数，不在扫描矩阵里。
