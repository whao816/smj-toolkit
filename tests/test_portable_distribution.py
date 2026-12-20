"""Synthetic, offline migration cases. No solver, site or research archive required."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from smj.cli import main
from smj.config import ClusterConfig
from smj.errors import ConfigError
from smj.phonon import assets, environment
from smj.phonon.fc import save_lead_fc
from smj.siesta.execution import resources
from smj.siesta.stages import validate_settings


def test_no_implicit_remote_library_or_local_substitution(tmp_path, monkeypatch):
    from smj import electrode_library as library

    monkeypatch.setattr(library, "COMMON_LIBRARY_GLOBS", (str(tmp_path),))
    assert library._candidate_files(None, "a") == [tmp_path / "a"]
    assert library._candidate_files("missing", "a") == [library.Path("missing/a")]
    assert library._remote_candidates(None, "a") == []
    assert library._remote_candidates("/explicit", "a") == ["/explicit/a"]


def test_host_is_not_a_resource_policy():
    cfg = SimpleNamespace(cluster=ClusterConfig(host="example", ntasks=4, gres="gpu:1"),
                          siesta={})
    stage = "siesta_junction_relax"
    with pytest.raises(ConfigError, match="resource_profile"):
        resources(cfg, stage)
    with pytest.raises(ConfigError, match="resource_profile"):
        validate_settings({"resource_profile": "unknown"})
    cfg.siesta = {"resource_profile": "standard"}
    assert resources(cfg, stage)["solver"] is None
    cfg.siesta = {"resource_profile": "single-gpu"}
    spec = resources(cfg, stage)
    cfg.cluster.host = "other"
    assert resources(cfg, stage) == spec
    assert (spec["solver"], spec["gres"], spec["ntasks"], spec["bind"]) == (
        "elpa-gpu", "gpu:1", 4, "gpu-local")
    assert resources(cfg, "tbtrans_te")["bind"] == "compact"
    for key in ("reuse_relax_from", "fixed_geometry_from"):
        cfg.siesta[key] = "prior"
        assert resources(cfg, stage)["solver"] is None
        del cfg.siesta[key]
    for override in ({"solver": "dc"}, {"gres": None}, {"gres": "gpu:0"}):
        cfg.siesta["stage_resources"] = {stage: override}
        assert resources(cfg, stage)["gres"] == "gpu:0"
    cfg.cluster.ntasks = 8
    cfg.siesta.pop("stage_resources")
    assert resources(cfg, stage)["solver"] is None


def test_source_and_missing_asset(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(assets, "BUNDLED_LEAD_FC_DIR", tmp_path / "empty")
    assert main(["lead-fc", "--show"]) == 1
    assert "--source" in capsys.readouterr().err
    source = tmp_path / "input"
    lead = save_lead_fc(source, np.eye(6), element="Au", a_lattice_A=4,
                        in_plane=(1, 1), layers=2, n_atoms_per_layer=1, fc_cutoff_A=5)
    assert main(["lead-fc", "--source", str(source), "--show", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["sha256_actual"] == lead.sha256
    dest = tmp_path / "copy"
    assert main(["lead-fc", "--source", str(source / "lead_fc.json"),
                 "--export", str(dest)]) == 0
    cfg = SimpleNamespace(thermal=SimpleNamespace(lead_fc=str(dest)))
    assert environment._lead_fc_snapshot(cfg)["sha256"] == lead.sha256
    assert main(["lead-fc", "--source", str(source), "--export", str(dest)]) == 1
    (dest / "lead_fc.npy").write_bytes(b"bad")
    assert main(["lead-fc", "--source", str(dest), "--export", str(tmp_path / "bad")]) == 1
    assert not (tmp_path / "bad").exists()
    assert environment._lead_fc_snapshot(cfg)["sha256"] is None
    path = source / "lead_fc.json"
    meta = json.loads(path.read_text())
    for change in ({"force_constants_file": "../input/lead_fc.npy"}, {"sha256": ""},
                   {"units": "wrong"}, {"layers": 1}, {"schema": "unknown"},
                   {"a_lattice_A": float("nan")}, {"fc_cutoff_A": 0}):
        path.write_text(json.dumps(meta | change))
        assert main(["lead-fc", "--source", str(source), "--show"]) == 1
