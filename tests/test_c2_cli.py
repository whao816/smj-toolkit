"""C2 command contracts, strict output and tracking CLI."""
import json

import pytest

from smj import cli
from smj.siesta.io import sha
from test_c2 import c2_input


def test_evidence_command_is_offline_only(workdir, capsys, monkeypatch):
    response, manifest, _, _ = c2_input(workdir)
    monkeypatch.setattr(cli, "_load_config", lambda *a: pytest.fail("config must not load"))
    out = workdir / "out"
    assert cli.main(["evidence", str(manifest), "--out", str(out), "--json", "--plot"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["ok"] and payload["schema"] == "smj.c2.v1"
    assert (out / "c2.json").exists()
    assert payload["parameters"]["manifest_sha256"] == sha(manifest)


def test_track_command_writes_interrupted_diagnostic(workdir, capsys):
    from test_feature_tracking import _docs

    f, s = _docs(workdir, [-.2, -.15, -.1], [0, 1, 2], bad="double")
    out = workdir / "track"
    assert cli.main(["track", str(f), str(s), "--out", str(out), "--json", "--strict"]) == 1
    payload = json.loads(capsys.readouterr().out)
    assert not payload["ok"]
    assert payload["tracks"][0]["status"] == "interrupted"
    assert (out / "tracking.json").exists()
