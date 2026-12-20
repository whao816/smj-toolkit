"""Reproduce the portable kernel inventory without embedding local Git metadata."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "src/smj/junction"
TARGET = ROOT / "PROVENANCE.json"


def build_manifest():
    files = {}
    for path in sorted(ROOT.rglob("*")):
        if path == TARGET or "__pycache__" in path.parts or not path.is_file():
            continue
        if path.is_symlink() or path.resolve() != path:
            raise ValueError("linked kernel input")
        data = path.read_bytes()
        files[path.relative_to(ROOT).as_posix()] = {
            "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}
    return {"schema": "smj.vendor.v1", "upstream": "agenticdft/agenticdft/tools/junction",
            "upstream_commit": None, "repo_commit": None, "files": files,
            "local_patches": [], "note": "Portable source inventory only; see NOTICE.md and source headers."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    manifest = build_manifest()
    payload = (json.dumps(manifest, indent=2, ensure_ascii=False) + "\n").encode()
    if parser.parse_args().check:
        if not TARGET.is_file() or TARGET.read_bytes() != payload:
            raise SystemExit("kernel inventory mismatch")
    else:
        TARGET.write_bytes(payload)
    print("kernel files:", len(manifest["files"]))
