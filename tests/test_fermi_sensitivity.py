"""E_F 灵敏度诊断（可信度开发计划 C0）。

锁五件事：

* 平谱的 ``dlnG/dE_F`` ≈ 0（差分与积分口径自洽，不是符号错误）；
* 峰在费米能之上的体系，抬 E_F 增大 G，弹性为正；峰在之下则为负（符号物理上说得通）；
* 反解出的平移量能把 G 拉到目标（残差 ~1e-3），且取的是离 0 最近的解；
* 欠分辨网格（0.2 eV 步长，demo 那种）**如实拒绝**反解，不编造一个 ΔE_F；
* CLI ``smj analyze --fermi-sensitivity`` 走通并落 fermi-sensitivity.json。

归因分级是启发式、不参与判据，这里只查它出现在结果里、不查它对不对——那要
真实体系的物理判断，测试代替不了。
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import pytest

from smj.analysis import FERMI_SENSITIVITY_SCHEMA, fermi_sensitivity

EF_HARTREE = -0.188452434085


def _spectrum(n: int = 201, center: float = 0.30, width: float = 0.15,
              amplitude: float = 0.6, baseline: float = 0.05,
              span: float = 1.0):
    """(E_Ha, E-E_F eV, T)：洛伦兹状峰 + 本底；span 是半宽（eV）。"""
    rows = []
    for i in range(n):
        e = -span + 2.0 * span * i / (n - 1)
        t = amplitude * math.exp(-((e - center) / width) ** 2) + baseline
        rows.append((EF_HARTREE + e, e, t))
    return rows


def _write(path: Path, rows) -> Path:
    lines = ["# bias = 0.000000 V efermi = %.12f H" % EF_HARTREE]
    lines += ["%.10f %.10f %.10e" % row for row in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_flat_spectrum_has_near_zero_elasticity(workdir: Path) -> None:
    flat = [(EF_HARTREE + e, e, 0.05) for e in
            [-1.0 + 2.0 * i / 200.0 for i in range(201)]]
    data = fermi_sensitivity(_write(workdir / "flat.dat", flat))
    assert data["status"] == "ok"
    # 平谱上把权重整体平移不改变积分，弹性只应剩网格误差。
    assert abs(data["dlnG_dEf_per_eV"]) < 0.5


def test_elasticity_sign_follows_peak_side(workdir: Path) -> None:
    above = fermi_sensitivity(_write(workdir / "above.dat", _spectrum(center=0.30)))
    below = fermi_sensitivity(_write(workdir / "below.dat", _spectrum(center=-0.30)))
    # 峰在 E_F 之上：抬高 E_F 把峰拖进费米窗 → G 增大。
    assert above["dlnG_dEf_per_eV"] > 1.0
    # 峰在 E_F 之下：抬高 E_F 把峰推出窗 → G 减小。
    assert below["dlnG_dEf_per_eV"] < -1.0


def test_inversion_reaches_target_and_is_nearest_root(workdir: Path) -> None:
    rows = _spectrum(center=0.30)
    te = _write(workdir / "te.dat", rows)
    base = fermi_sensitivity(te)
    # 用"平移到 −shift_ev 时的电导"当目标：解必须回到 δ = −shift_ev。
    target = base["shifted"]["G_at_minus"]

    data = fermi_sensitivity(te, targets=[target])
    entry = data["inversion"][0]
    assert entry["reachable"] is True
    assert entry["delta_ev"] == pytest.approx(-base["shift_ev"], abs=1e-6)
    assert entry["L0_at_delta"] == pytest.approx(target, rel=1e-9)
    # 归因字段必须存在，但只是方向性提示。
    assert entry["attribution"] in {"level_alignment", "functional_gap",
                                    "contact_geometry"}
    assert entry["attribution_basis"]


def test_unreachable_target_is_refused(workdir: Path) -> None:
    te = _write(workdir / "te.dat", _spectrum())
    # 本底 0.05 之下没有解：无论如何平移费米能 G 都到不了 1e-3。
    data = fermi_sensitivity(te, targets=[1e-3])
    entry = data["inversion"][0]
    assert entry["reachable"] is False
    assert "未跨过" in entry["reason"]
    g_lo, g_hi = data["grid"]["reachable_G_over_G0"]
    assert g_lo < data["baseline"]["L0"] < g_hi
    assert entry["target_G_over_G0"] < g_lo


def test_underresolved_grid_refuses_inversion(workdir: Path) -> None:
    # 12 个点、0.2 eV 步长：demo 数据那种精度，差分与反解都应被拒。
    coarse = _spectrum(n=12, span=1.1)
    data = fermi_sensitivity(_write(workdir / "coarse.dat", coarse),
                             targets=[0.01])
    assert data["status"] == "underresolved"
    assert data["grid"]["resolved"] is False
    entry = data["inversion"][0]
    assert entry["reachable"] is False
    assert "欠分辨" in entry["reason"]
    assert any("欠分辨" in w for w in data["warnings"])


def test_nonpositive_target_is_refused(workdir: Path) -> None:
    te = _write(workdir / "te.dat", _spectrum())
    entry = fermi_sensitivity(te, targets=[0.0])["inversion"][0]
    assert entry["reachable"] is False
    assert "必须为正" in entry["reason"]


def test_output_roundtrip_is_strict_json(workdir: Path) -> None:
    te = _write(workdir / "te.dat", _spectrum())
    out = workdir / "out" / "fermi-sensitivity.json"
    fermi_sensitivity(te, targets=[0.02], output=out)
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["schema"] == FERMI_SENSITIVITY_SCHEMA
    assert data["shift_ev"] == pytest.approx(0.01)
    # allow_nan=False 已保证没有 NaN/Infinity 漏进文件。
    assert json.dumps(data, allow_nan=False)


def test_cli_fermi_sensitivity_writes_artifact(workdir: Path, monkeypatch) -> None:
    from smj import cli

    te = _write(workdir / "te.dat", _spectrum())
    out_run = workdir / "run"

    class _Cfg:
        name = "demo"
        run_dir = out_run
        transport = type("T", (), {"temperature": 300.0, "backend": "transiesta"})()

    monkeypatch.setattr(cli, "_load_config", lambda args: _Cfg())
    args = argparse.Namespace(fermi_sensitivity=True, shift_ev=0.01,
                              target=[0.06], te=str(te), json=True)
    assert cli.cmd_analyze(args) == cli.EXIT_OK

    out = out_run / "junction_analyze" / "fermi-sensitivity.json"
    assert out.is_file()
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["inversion"][0]["reachable"] is True
