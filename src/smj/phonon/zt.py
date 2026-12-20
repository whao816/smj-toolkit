"""Guard the boundary between the finite electronic and periodic phonon devices."""
from __future__ import annotations

import json
import math
from pathlib import Path

from ..provenance import sha256_file


def unavailable(code, reason, **evidence):
    return dict(available=False, zt_total=None, reason_code=code, reason=reason, **evidence)


def device_check(electronic, phonon, temperature, *, thermal_result=None):
    """Check necessary conditions. Neither current producer certifies a shared device.

    A phonon result cannot contain its own file digest. Check both collected
    receipts at report time, not a previous thermal.json during a new collect.
    """
    electronic = Path(electronic)
    try:
        data = json.loads(electronic.read_bytes())
    except (OSError, ValueError):
        return unavailable("device_mapping_missing", "缺少可读的电子 results.json")
    block = data.get("junction", data) if isinstance(data, dict) else {}
    try:
        t = float(block["temperature_K"])
        temp = float(temperature)
    except (KeyError, TypeError, ValueError, OverflowError):
        return unavailable("device_mapping_missing", "缺有效电子或声子温度 temperature_K")
    if not (math.isfinite(t) and math.isfinite(temp) and t > 0 and temp > 0):
        return unavailable("device_mapping_missing", "电子或声子温度无效")
    if not math.isclose(t, temp, rel_tol=1e-10):
        return unavailable("device_mismatch", "电子与声子温度不一致",
                           electronic_temperature_K=t, phonon_temperature_K=temp)
    evidence = {"temperature_K": temp}
    if thermal_result is not None:
        root = electronic.parent.parent
        evidence["electronic_results_sha256"] = sha256_file(electronic)
        evidence["thermal_results_sha256"] = sha256_file(thermal_result)
        try:
            stages = json.loads((root / "state.json").read_bytes())["stages"]
            for stage, path, key in (("junction_analyze", electronic, "electronic_results_sha256"),
                                     ("thermal_analyze", thermal_result, "thermal_results_sha256")):
                receipt = stages[stage]
                recorded = [v for k, v in receipt["outputs_sha256"].items() if Path(k).name == path.name]
                if receipt["status"] != "collected" or len(recorded) != 1 or not recorded[0]:
                    raise ValueError("missing receipt")
                if recorded[0] != evidence[key]:
                    return unavailable("device_mismatch", f"{stage} 结果摘要不符", **evidence)
        except (OSError, KeyError, TypeError, ValueError, AttributeError):
            return unavailable("device_mapping_missing", "缺少两条链的已采集结果摘要", **evidence)
    # The two native producers use geometry.in, but the periodic slab and the
    # cluster have no common atom/contact map. Even equal bytes alone would
    # not prove matching left/right contacts or electrode boundary conditions.
    geom_e = sha256_file(electronic.parent.parent / "aims_scf/geometry.in")
    geom_ph = sha256_file(phonon)
    evidence.update(electronic_geometry_sha256=geom_e, phonon_geometry_sha256=geom_ph)
    if geom_e and geom_ph and geom_e != geom_ph:
        return unavailable("device_mismatch", "电子和声子器件几何摘要不同，未建立同器件映射", **evidence)
    return unavailable("device_mapping_missing", "缺少可核验的同器件映射、两端接触及电极边界证据",
                       **evidence)
