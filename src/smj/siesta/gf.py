"""Opt-in TBtrans electrode Green-function storage on the compute filesystem."""
from __future__ import annotations

import re

from ..errors import ConfigError, StageError
from ..provenance import canonical_json, sha256_text
from .io import VERSION, sha


GF_FILES = ("device.TBTGFLeft", "device.TBTGFRight")


def validate_gf(option):
    if option in ("off", "save"):
        return
    if (not isinstance(option, dict) or set(option) != {"reuse_from"} or
            not isinstance(option["reuse_from"], str) or
            not re.fullmatch(r"(?=.{1,40}$)[A-Za-z0-9]+(?:-[A-Za-z0-9]+)*", option["reuse_from"])):
        raise ConfigError("siesta.tbtrans_gf expects off, save or {reuse_from: run-name}")


def gf_plan(option, directory, kgrid, spin, fermi):
    """Bind both GF files to the exact lead, contour and boundary conditions."""
    validate_gf(option)
    if option == "off":
        return "TBT.Elecs.Gf.Reuse false\n", {}, [], []
    source = option.get("reuse_from") if isinstance(option, dict) else None
    fdf = (directory / "transiesta.fdf").read_text(encoding="utf-8")
    # The scattering-region coordinates do not enter the electrode surface GF.
    # Retain the cell, electrode blocks (incl. direction), bias and all other settings.
    boundary = re.sub(r"(?ims)^%block AtomicCoordinatesAndAtomicSpecies\s*$.*?"
                      r"^%endblock AtomicCoordinatesAndAtomicSpecies\s*$", "", fdf)
    key = sha256_text(canonical_json({
        "version": VERSION, "electrode": sha(directory / "electrode.HSX"),
        "energies": sha(directory / "energies.dat"), "kgrid": list(kgrid), "spin": spin,
        "fermi_eV": fermi, "boundary": boundary, "voltage_eV": 0,
    }))
    flags = "TBT.Elecs.Out-of-core true\nTBT.Elecs.Gf.Reuse " + ("true\n" if source else "false\n")
    files = " ".join(GF_FILES)
    # Keep the very large binaries on the cluster. Never open the source files
    # through symlinks: TBtrans may try to regenerate a missing or invalid file.
    before = [f'gf_key="{key} $(sha256sum "$(command -v tbtrans)" | cut -d" " -f1)"',
              f'for f in {files}; do test ! -e "$f" && test ! -L "$f" || exit 1; done']
    after = [f'for f in {files}; do test -s "$f"; done']
    if source:
        before += [f'gf_source="../../{source}/tbtrans_te"',
                   'test "$(head -n1 "$gf_source/gf-cache.sha256")" = "$gf_key"',
                   'test "$(sha256sum "$gf_source/gf-cache.sha256" | cut -d" " -f1)" = '
                   '"$(awk \'$2=="gf-cache.sha256" || $2=="*gf-cache.sha256"{print $1}\' "$gf_source/output.sha256")"',
                   f'for f in {files}; do cp --reflink=auto --no-clobber "$gf_source/$f" "$f"; done',
                   f'sha256sum {files} | diff - <(tail -n+2 "$gf_source/gf-cache.sha256")']
        after += [f'''grep -Fq "Using GF-file '{name}'" tbtrans.out''' for name in GF_FILES]
    after += [f'{{ echo "$gf_key"; sha256sum {files}; }} > gf-cache.sha256']
    if source:
        after.append('cmp gf-cache.sha256 "$gf_source/gf-cache.sha256"')
    return flags, {"key": key, "source": source}, before, after


def verify_gf_receipt(directory, plan):
    lines = (directory / "gf-cache.sha256").read_text(encoding="ascii").splitlines()
    if (len(lines) != 3 or not re.fullmatch(plan["key"] + " [a-f0-9]{64}", lines[0])
            or any(not re.fullmatch(r"[a-f0-9]{64} [ *]" + re.escape(name), line)
                   for name, line in zip(GF_FILES, lines[1:]))):
        raise StageError("tbtrans_te: invalid electrode GF receipt")
