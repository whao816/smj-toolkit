# 测试与离线演练

本页补充 `README.md` §7 省略的演练细节：用 `smj.testing.FakeTransport` 在内存里走完
「清理 → 上传 → sbatch → 记录 job id」，不连集群、不跑真实程序。

## FakeTransport 演练

```python
from smj.config import load_config
from smj.runner import StageRunner
from smj.testing import FakeTransport
from smj.transport import CommandResult

transport = FakeTransport()

def on_run(command, cwd, timeout):
    if "sbatch" in command:
        return CommandResult(0, "Submitted batch job 4242")
    return None

config = load_config("smj.yaml")
config.run.mode = "slurm-ssh"        # 演练远端链路需 slurm-ssh（local 不演练上传/sbatch）
config.cluster.host = "fake-cluster"
config.cluster.remote_root = "~/smj-runs"
config.cluster.partition = "main"
runner = StageRunner(config, transport=transport, dry_run=False)
runner.prepare("molecule_opt")
sub = runner.submit("molecule_opt")  # 只走内存：清理 → 上传 → 记录 job_id=4242
print(sub["job_id"], sub["cleaned"], len(sub["uploaded"]))
```

`--wait` 的轮询探针是一条 shell 命令，FakeTransport 需要按 `@@SENT/@@QRC/@@ID` 协议模拟
输出（可参考 `tests/test_state_machine.py` 的 `_SbatchTransport`）；只验证提交/清理逻辑时
到 `submit` 为止即可。FakeTransport 不模拟排队与真实程序行为。

## 其他约定

- `local` 模式需要 `bash`（Windows 上装 Git-Bash/WSL 并加入 PATH）；没有 bash 时
  `LocalTransport` 会明确报错并建议改用 `dry-run`。
- 仓库测试：`python -m pytest -q`（CI 覆盖 Python 3.10–3.14 / Ubuntu 与 3.12–3.14 / Windows）。
- 内核或 demo 改动前后跑 `scripts/gen_junction_provenance.py --check` 与
  `scripts/gen_demo_reference.py --check`（CI 同款）。
