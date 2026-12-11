# 故障排查

| 现象 | 先看 |
|---|---|
| `smj init` 说配置已存在 | 加 `--force`，或换目录 |
| 阶段卡在 `pending` | 先 `--prepare`；`smj status` 看 note |
| `--submit` 报「尚未 prepare」 | 先 `smj stage <stage> --prepare` |
| 远端提交失败 | `smj preflight`；看 `cluster.env` 的 `g16root`/`aims_bin`/`aitranss_bin` |
| 轮询一直 `waiting` | 正常排队或超时；`smj stage <stage> --wait` 可重复执行 |
| `failed` 且 exit_code 非 0 | 看 `<stage>/slurm-*.out`、`aims.out`/`mol.log` 尾部 |
| 报告没更新 | `smj report --force`（默认跳过已存在文件） |
| 独立复核与管线不一致 | `smj analyze` 的 `independent_check` 结果，先查单位/口径 |

## 排查顺序

1. `smj status` 看状态与 note；`smj audit` 对账 state 与阶段目录/产物。
2. 提交前问题跑 `smj preflight`（非 `dry-run` 时含 SSH/远端目录/二进制/许可）。
3. 计算侧看 `<stage>/slurm-*.out` 与 `aims.out`/`mol.log` 尾部；FHI-aims 的
   `Present geometry is converged` 与 `Have a nice day` 不是同一件事。
4. 报告与判定：`smj report --force` 重生成；连接核对签名失效时看
   `connection_check_audit.json`，必要时重新 `smj review --approve --who <名字>`。
