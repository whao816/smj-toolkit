"""Release checks must fail closed even if an archive is internally consistent."""
import importlib.util
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.fixture(scope="module")
def gate():
    path = Path(__file__).resolve().parents[1] / "scripts/check_release.py"
    spec = importlib.util.spec_from_file_location("release_gate", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_identity_requires_matching_tree_tag_and_clean_checkout(gate):
    tree = "a" * 40
    gate.check_identity(tree, tree, "", "v" + gate.version())
    for expected, dirty, tag in [
        ("b" * 40, "", ""), (tree[:7], "", ""),
        (tree, "?? src/smj/forgot.py", ""), (tree, "", "v0.0.0"),
    ]:
        with pytest.raises(ValueError):
            gate.check_identity(tree, expected, dirty, tag)


@pytest.mark.parametrize("ref", ["missing", "different", "same"])
def test_cli_checks_real_tag_target(gate, monkeypatch, ref):
    head, tree, tag = "a" * 40, "b" * 40, "v" + gate.version()

    def git(*args):
        if args == ("rev-parse", "--verify", f"refs/tags/{tag}^{{commit}}"):
            if ref == "missing":
                raise subprocess.CalledProcessError(128, args)
            return head if ref == "same" else "c" * 40
        return {("rev-parse", "--show-toplevel"): str(gate.ROOT),
                ("rev-parse", "HEAD^{tree}"): tree, ("rev-parse", "HEAD"): head,
                ("status", "--porcelain", "-uall"): ""}[args]

    monkeypatch.setattr(gate, "git", git)
    monkeypatch.setattr(sys, "argv", ["check_release.py", "tree", "--tag", tag, "--expected-tree", tree])
    if ref == "same":
        gate.main()
    else:
        with pytest.raises(ValueError, match="tag"):
            gate.main()


def test_tree_alone_does_not_prove_reviewed_commit(gate, monkeypatch):
    tree = "b" * 40
    values = {("rev-parse", "--show-toplevel"): str(gate.ROOT),
              ("rev-parse", "HEAD^{tree}"): tree, ("rev-parse", "HEAD"): "a" * 40,
              ("status", "--porcelain", "-uall"): ""}
    monkeypatch.setattr(gate, "git", lambda *args: values[args])
    monkeypatch.setattr(sys, "argv", ["check_release.py", "tree", "--expected-tree", tree,
                                      "--expected-commit", "c" * 40])
    with pytest.raises(ValueError, match="commit mismatch"):
        gate.main()


@pytest.mark.parametrize("extra", [
    "runs/one/state.json", "demo/local/species/79_Au_default",
    "docs/validation-data/input.json", "docs/.tmp/draft.md",
    "src/smj/../external.py", "src/smj/untracked.py",
])
def test_inventory_rejects_extras(gate, extra):
    expected = {"src/smj/cli.py"}
    with pytest.raises(ValueError):
        gate.check_members([*expected, extra], expected)


def test_inventory_rejects_duplicates_omissions_and_private_paths(gate):
    gate.check_members(["a", "b"], {"a", "b"})
    with pytest.raises(ValueError):
        gate.check_members(["a", "b", "a"], {"a", "b"})
    with pytest.raises(ValueError):
        gate.check_members(["a"], {"a", "b"})
    for path in ["docs/validation-data/file", "demo/local/species/79_Au_default",
                 "runs/a/file", "docs/../private", "docs/.tmp/draft.md"]:
        with pytest.raises(ValueError):
            gate.check_members([path], {path})


def test_minimal_is_not_a_full_install(gate):
    extras = {"pytest", "netCDF4", "matplotlib"}
    gate.check_profile("minimal", set())
    gate.check_profile("all", extras)
    with pytest.raises(ValueError):
        gate.check_profile("minimal", {"netCDF4"})
    with pytest.raises(ValueError):
        gate.check_profile("all", extras - {"matplotlib"})


def test_site_inputs_are_not_public_even_if_their_paths_look_normal(gate):
    gate.check_payload("docs/tutorial.md", b"Use the FHI-aims code project defaults.")
    for data in (b"xc pbe\n#  FHI-aims code project\n#\n", b"input: " + b"C:" + b"/Users" + b"/local/file"):
        with pytest.raises(ValueError):
            gate.check_payload("docs/examples/sample.in", data)
