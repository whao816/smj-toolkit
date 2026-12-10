"""C14：demo 基线写入只允许新增键（2026-12-09）。

``--check`` 早已在 CI 的 demo job 里跑（谱变了/积分口径变了就红）。这里补的是
**写入侧**：以前重跑脚本会无条件覆盖基线，等于"把红改成绿"。现在既有值变化
必须 ``--force``，否则拒绝写入。
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load_script():
    """按文件路径加载 ``scripts/gen_demo_reference.py``（它不在包里）。"""
    path = ROOT / "scripts" / "gen_demo_reference.py"
    spec = importlib.util.spec_from_file_location("gen_demo_reference_guard", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


script = _load_script()


def _write(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")


def test_diff_reports_changed_and_added():
    old = {"a": 1, "demos": {"x": {"v": 2.0}}, "gone": True}
    new = {"a": 1, "demos": {"x": {"v": 2.5}, "y": {"v": 0.1}}}
    changed, added = script.diff_reference(old, new)
    assert any("demos/x/v" in item for item in changed)
    assert any("gone" in item for item in changed)
    assert "demos/y/v" in added


def test_update_refuses_to_change_existing_value(workdir):
    target = workdir / "ref.json"
    expected = script.build_reference()
    tampered = json.loads(json.dumps(expected))
    tampered["demos"] = {}
    first = sorted(expected["demos"])[0]
    tampered["demos"][first] = dict(expected["demos"][first])
    tampered["demos"][first]["S_uV_per_K"] += 1.0
    _write(target, tampered)
    before = target.read_text(encoding="utf-8")

    code = script.main(["--output", str(target)])
    assert code == 1
    assert target.read_text(encoding="utf-8") == before


def test_update_accepts_new_keys(workdir):
    target = workdir / "ref.json"
    expected = script.build_reference()
    trimmed = json.loads(json.dumps(expected))
    dropped = sorted(trimmed["demos"])[-1]
    trimmed["demos"].pop(dropped)
    _write(target, trimmed)

    code = script.main(["--update", "--output", str(target)])
    assert code == 0
    rewritten = json.loads(target.read_text(encoding="utf-8"))
    assert dropped in rewritten["demos"]


def test_force_overwrites(workdir):
    target = workdir / "ref.json"
    expected = script.build_reference()
    tampered = json.loads(json.dumps(expected))
    tampered["tolerance"]["log10_G_over_G0_like"]["abs"] = 0.2
    _write(target, tampered)

    assert script.main(["--output", str(target)]) == 1
    code = script.main(["--force", "--output", str(target)])
    assert code == 0
    assert json.loads(target.read_text(encoding="utf-8"))["tolerance"]
