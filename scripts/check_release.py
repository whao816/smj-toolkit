"""Verify the candidate checkout, built files, or a clean installation."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
OPTIONAL = {"matplotlib", "netCDF4", "pytest"}


def version() -> str:
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    match = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M)
    if not match:
        raise ValueError("missing project version")
    return match[1]


def git(*args: str) -> str:
    return subprocess.check_output(["git", *args], cwd=ROOT).decode("utf-8").strip()


def check_identity(tree: str, expected: str, dirty: str, tag: str) -> None:
    if dirty:
        raise ValueError("candidate checkout is not clean:\n" + dirty)
    if expected and tree != expected:
        raise ValueError(f"candidate tree mismatch: {tree} != {expected}")
    if tag and tag != "v" + version():
        raise ValueError(f"tag {tag} does not match package version {version()}")


def check_members(names: list[str], expected: set[str]) -> None:
    actual = set(names)
    if len(actual) != len(names) or actual != expected:
        raise ValueError(f"duplicate or unexpected archive inventory: {sorted(actual ^ expected)}")
    forbidden = {"runs", "species", "saved_structures", "validation-data", ".git",
                 ".venv", ".tmp", "archive", "presentation", "__pycache__", ".."}
    for name in actual:
        path = PurePosixPath(name)
        if (path.is_absolute() or str(path) != name or "\\" in name
                or ":" in name or forbidden.intersection(path.parts)):
            raise ValueError(f"not for distribution: {name}")


def check_payload(name: str, data: bytes) -> None:
    # Site files can also occur embedded in control.in, not just under species/.
    if re.search(rb"(?m)^#\s*FHI-aims code project\s*$", data):
        raise ValueError(f"unreviewed FHI-aims defaults in {name}")
    if re.search(rb"(?i)\b[a-z]:[/\\]+(?:users|[\w-]+_projects|[\w-]+_sessions)[/\\]", data):
        raise ValueError(f"workstation path in {name}")


def source_inventory(tracked: set[str]) -> set[str]:
    if "PUBLIC.sha256" in tracked:
        return tracked - {".github/workflows/ci.yml", ".gitignore", ".gitattributes"}
    docs = (ROOT / "scripts/sdist-docs.txt").read_text(encoding="utf-8").splitlines()
    demo = json.loads((ROOT / "demo/demo-reference.json").read_bytes())["demos"]
    if not demo or not all(n.endswith("/aitranss_te/TE.dat") for n in demo):
        raise ValueError("invalid demo inventory")
    source = {n for n in tracked if n.startswith(("src/", "scripts/", "tests/"))}
    source.update({"pyproject.toml", "LICENSE", "README.md", "CHANGELOG.md",
                   "demo/demo-reference.json", "demo/siesta-au111/smj.yaml",
                   "demo/azulene-26-dithiol/molecule.xyz"})
    source.update(docs)
    source.update("demo/" + n for n in demo)
    if source - tracked:
        raise ValueError(f"untracked release inputs: {sorted(source - tracked)}")
    return source


def check_dist() -> None:
    """Use the Git inventory, not the builder's globs, as the source of truth."""
    tracked = set(git("ls-files", "-z").rstrip("\0").split("\0"))
    runtime = {n[4:] for n in tracked if n.startswith("src/smj/")}
    source = source_inventory(tracked)
    if "PUBLIC.sha256" in tracked:
        check_identity("", "", git("status", "--porcelain", "-uall"), "")
        for n in tracked:
            if (ROOT / n).is_symlink() or "/phonon/data/" in n or n.startswith("demo/"):
                raise ValueError(f"non-public source: {n}")
            check_payload(n, (ROOT / n).read_bytes())
    stem = f"smj_toolkit-{version()}"
    info = stem + ".dist-info/"
    metadata = {info + n for n in ("licenses/LICENSE", "METADATA", "WHEEL",
                                    "entry_points.txt", "top_level.txt", "RECORD")}
    if "PUBLIC.sha256" in tracked:
        metadata.add(info + "licenses/NOTICE.md")
    wheel = ROOT / "dist" / (stem + "-py3-none-any.whl")
    sdist = ROOT / "dist" / (stem + ".tar.gz")
    if set(wheel.parent.iterdir()) != {wheel, sdist}:
        raise ValueError("dist/ must contain exactly the two current candidate artifacts")
    with zipfile.ZipFile(wheel) as z, tarfile.open(sdist) as t:
        check_members(z.namelist(), runtime | metadata)
        check_members(t.getnames(), {stem + "/" + n for n in source | {"PKG-INFO"}})
        if any(not m.isfile() for m in t):
            raise ValueError("non-file member in sdist")
        for item in z.infolist():
            if (item.external_attr >> 16) & 0o170000 not in (0, 0o100000):
                raise ValueError(f"non-file member in wheel: {item.filename}")
            check_payload(item.filename, z.read(item))
        if z.read(info + "licenses/LICENSE") != (ROOT / "LICENSE").read_bytes():
            raise ValueError("wheel license mismatch")
        if ("PUBLIC.sha256" in tracked
                and z.read(info + "licenses/NOTICE.md") != (ROOT / "NOTICE.md").read_bytes()):
            raise ValueError("wheel notice mismatch")
        for n in runtime:
            if z.read(n) != (ROOT / "src" / n).read_bytes():
                raise ValueError(f"wheel content changed: {n}")
        for n in source:
            data = t.extractfile(stem + "/" + n).read()
            check_payload(n, data)
            if data != (ROOT / n).read_bytes():
                raise ValueError(f"sdist content changed: {n}")
        if z.read(info + "METADATA") != t.extractfile(stem + "/PKG-INFO").read():
            raise ValueError("wheel and sdist metadata differ")
        print(f"wheel: {len(z.namelist())}; sdist: {len(t.getnames())}")
    for path in (wheel, sdist):
        print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name)


def check_profile(profile: str, installed: set[str]) -> None:
    expected = OPTIONAL if profile == "all" else set()
    if installed != expected:
        raise ValueError(f"unexpected {profile} extras: {sorted(installed ^ expected)}")


def smoke(profile: str) -> None:
    """Run with the target venv's python -I. Never use a CLI found on PATH."""
    import smj

    prefix = Path(sys.prefix).resolve()
    if (sys.prefix == sys.base_prefix or not sys.flags.isolated
            or not Path(smj.__file__).resolve().is_relative_to(prefix)):
        raise ValueError("run in a clean venv using python -I, not an editable install")
    if not smj.__version__ == importlib.metadata.version("smj-toolkit") == version():
        raise ValueError("imported package version does not match metadata and checkout")
    modules = {m for m in OPTIONAL if importlib.util.find_spec(m) is not None}
    check_profile(profile, modules)
    for name in sorted(modules):
        __import__(name)
    exe = Path(sys.executable).with_name("smj.exe" if os.name == "nt" else "smj")
    env = dict(os.environ, PYTHONPATH="", PYTHONNOUSERSITE="1", PYTHONUTF8="1")
    with tempfile.TemporaryDirectory() as directory:
        def cli(*args: str) -> str:
            return subprocess.check_output([str(exe), *args], cwd=directory, env=env,
                                           encoding="utf-8", timeout=90)

        if cli("--version").strip() != "smj " + version():
            raise ValueError("installed CLI version mismatch")
        cli("verify")
        cli("verify", "--metamorphic")
        if (ROOT / "PUBLIC.sha256").exists():
            result = subprocess.run([str(exe), "lead-fc", "--show"], cwd=directory,
                                    env=env, encoding="utf-8", capture_output=True, timeout=90)
            if result.returncode != 1 or "--source" not in result.stderr:
                raise ValueError("unexpected bundled asset or missing migration guidance")
            from smj.phonon.fc import save_lead_fc
            import numpy as np

            asset = save_lead_fc(Path(directory, "input"), np.eye(6), element="Au",
                                 a_lattice_A=4., n_atoms_per_layer=1, layers=2,
                                 in_plane=(1, 1), fc_cutoff_A=5.)
            if json.loads(cli("lead-fc", "--source", "input", "--json"))["sha256_actual"] != asset.sha256:
                raise ValueError("explicit lead FC identity mismatch")
        else:
            cli("lead-fc", "--show")
        Path(directory, "molecule.xyz").write_text("2\nsmoke\nC 0 0 0\nH 1.09 0 0\n")
        cli("init", ".", "--name", "smoke", "--xyz", "molecule.xyz", "--mode", "dry-run")
        cli("plan", "-c", "smj.yaml")
    print(profile, smj.__version__, smj.__file__, "OK")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    tree = commands.add_parser("tree")
    tree.add_argument("--expected-tree", default="")
    tree.add_argument("--expected-commit", default="")
    tree.add_argument("--tag", default="")
    commands.add_parser("dist")
    commands.add_parser("smoke").add_argument("profile", choices=("minimal", "all"))
    args = parser.parse_args()
    if args.command == "smoke":
        smoke(args.profile)
        return
    if Path(git("rev-parse", "--show-toplevel")).resolve() != ROOT:
        raise ValueError("must run in the candidate Git checkout")
    if args.command == "tree":
        actual = git("rev-parse", "HEAD^{tree}")
        head = git("rev-parse", "HEAD")
        check_identity(actual, args.expected_tree, git("status", "--porcelain", "-uall"), args.tag)
        if args.expected_commit and args.expected_commit != head:
            raise ValueError(f"candidate commit mismatch: {head} != {args.expected_commit}")
        if args.tag:
            # Resolve both annotated and lightweight tags; a version string alone
            # does not prove that a tag exists or targets this exact commit.
            try:
                target = git("rev-parse", "--verify", f"refs/tags/{args.tag}^{{commit}}")
            except subprocess.CalledProcessError as exc:
                raise ValueError(f"cannot resolve local tag {args.tag} to a commit") from exc
            if target != head:
                raise ValueError(f"tag {args.tag} points to {target}, not {head}")
        print("commit", head, "tree", actual, "version", version())
    else:
        check_dist()


if __name__ == "__main__":
    main()
