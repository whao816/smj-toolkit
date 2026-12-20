"""Comparison keys from collected settings and measured contacts, not run names."""
from __future__ import annotations

from collections import Counter
from pathlib import Path

from .contact_geometry import SIDES, read_atoms
from .provenance import canonical_json, sha256_text
from .response_input import Archive, InputError
from .siesta.io import read_json
from .state import RunState


def _scf_file(archive, stage, receipts, name):
    relative = f"{stage}/{name}"
    if not (archive.root / relative).is_file():
        return None
    digest = archive.record_file(relative, receipts)
    if relative not in archive.info["missing_digests"]:
        return digest
    return None


def _periodic(key, cfg, archive, state, missing):
    options = dict(cfg.get("siesta", {}))
    for k in ("reuse_relax_from", "fixed_geometry_from", "reuse_scf_from", "electrode_reuse"):
        options[k] = bool(options.get(k))  # origin path is not a physical parameter
    contact = options.pop("contact", {})
    options["contact"] = {k: v for k, v in contact.items() if k not in SIDES}
    for side in SIDES:
        for k, v in contact.get(side, {}).items():
            field = "height_A" if k == "height" else k
            key[f"{side}.configured.{field}"] = v
    for field in ("spin", "basis", "pseudopotentials", "electrode", "device_kgrid", "electrode_kgrid"):
        if not options.get(field):
            missing.append("siesta." + field)
    for field in ("slab_layers", "principal_layers", "movable_layers", "in_plane"):
        if options.get("electrode", {}).get(field) is None:
            missing.append("siesta.electrode." + field)
    meta = read_json(archive.root / "tbtrans_te/spectrum.json")
    key["sampling.kgrid"] = meta.get("kgrid")
    key["sampling.smearing_eV"] = meta.get("smearing_eV")
    if options.get("tbtrans_kgrid") and meta.get("kgrid") and options["tbtrans_kgrid"] != meta["kgrid"]:
        raise InputError("identity_conflict", "实际与配置 tbtrans_kgrid 不符")
    stage = "transiesta_scf"
    receipts = state.stage(stage).inputs_sha256
    if _scf_file(archive, stage, receipts, "transiesta.fdf"):
        lines = (archive.root / stage / "transiesta.fdf").read_text(encoding="utf-8").splitlines()
        settings = {parts[0].lower(): " ".join(parts[1:]) for line in lines if (parts := line.split())}
        for field in ("xc.functional", "xc.authors", "meshcutoff", "electronictemperature", "spin"):
            key["scf." + field] = settings.get(field)
        # FDF files produced by the toolkit spell out each species' basis.
        basis = {}
        inside = False
        for line in lines:
            if line.strip().lower() == "%endblock pao.basissizes":
                break
            if inside and line.strip():
                element, size = line.split()
                basis[element] = size
            if line.strip().lower() == "%block pao.basissizes":
                inside = True
        if not basis:
            missing.append("scf.PAO.BasisSizes")
        elif basis != options.get("basis"):
            raise InputError("identity_conflict", "实际与配置的 PAO.BasisSizes 不符")
    else:
        missing.append("transiesta_scf/transiesta.fdf")
    pseudos = options.pop("pseudopotentials", {})
    if set(pseudos) != set(options.get("basis", {})):
        missing.append("siesta.basis/pseudopotentials")
    for element in pseudos:
        if not element.isalpha():
            raise ValueError("赝势元素无效")
        key[f"pseudo.{element}"] = _scf_file(archive, stage, receipts, f"{element}.psml")
    key.update({"siesta." + k: v for k, v in options.items()})


def _cluster(key, cfg, archive, state, missing):
    # control.in includes the actual method and species basis, not just a label.
    key["scf.control_sha256"] = _scf_file(
        archive, "aims_scf", state.stage("aims_scf").inputs_sha256, "control.in")
    meta = read_json(archive.root / "electrode_build/electrode_metadata.json")
    library = meta.get("library_cluster")
    if isinstance(library, dict):
        key["electrode.library_sha256"] = library.get("sha256")
    summary = {}
    if (archive.root / "aims_tip_relax/input_summary.json").is_file() and state.status("aims_tip_relax") == "collected":
        summary = read_json(archive.root / "aims_tip_relax/input_summary.json")
    for side in SIDES:
        key[f"{side}.metal_count"] = len(meta.get(f"{side}_electrode_indices", [])) or None
        key[f"{side}.tip_direction"] = cfg.get("electrode", {}).get("tip_direction") or summary.get(side + "_direction")
        if summary.get(side + "_direction"):
            key[f"{side}.configured.tip_direction"] = summary[side + "_direction"]
    if cfg.get("electrode", {}).get("source") == "library" and not key.get("electrode.library_sha256"):
        missing.append("electrode.library_sha256")


def _composition(root, periodic):
    """Count the junction molecule after stripping, not the metal layers/tips."""
    if periodic:
        device = read_json(root / "siesta_junction_relax/final_geometry.json")
        ids = list(device["mapping"]["original_to_device"].values())
        elements = device["elements"]
        if len(set(ids)) != len(ids) or any(type(i) is not int or not 1 <= i <= len(elements) for i in ids):
            raise InputError("identity_conflict", "无效的分子到器件原子映射")
        return dict(Counter(elements[i-1] for i in ids))
    meta = read_json(root / "electrode_build/electrode_metadata.json")
    metals = {i for side in SIDES for i in meta.get(side + "_electrode_indices", [])}
    atoms = read_atoms(root / "aims_scf/geometry.in")
    return dict(Counter(a.element for i, a in enumerate(atoms, 1) if i not in metals))


def protocol(source, params):
    """Return invariant fields, plus the exact fields that cannot be established."""
    root = Path(source["run_dir"])
    archive = Archive(root)
    state = RunState.load(root / "state.json")
    spec = read_json(root / "run_spec.json") if source.get("run_spec_sha256") else {}
    cfg = spec.get("config", {})
    contact = source["contact"]
    key = {k: source.get(k) for k in ("backend", "energy_grid_sha256", "spin_convention")}
    key["geometry_kind"] = contact.get("geometry_kind")
    missing = [k for k in ("molecule_sha256", "protocol_sha256", "geometry_sha256", "job_id") if not source.get(k)]
    if source["hash_status"] != "verified" or source["contact_hash_status"] != "verified":
        missing.append("unverified_hash")
    if contact["status"] != "ok":
        missing.extend(contact["reason_codes"])
    for section, required, ignore in (
        ("molecule", ("charge", "multiplicity", "opt_engine"), {"xyz", "family"}),
        ("electrode", ("element", "vdw", "pin_contact"),
         {"left_anchor", "right_anchor", "library_dir", "tip_direction"}),
        ("transport", ("energy_window", "energy_window_unit"), {"backend", "extra_outputs", "require_te_out"}),
    ):
        part = cfg.get(section, {})
        for field in required:
            if part.get(field) is None:
                missing.append(f"{section}.{field}")
        key.update({f"{section}.{k}": v for k, v in part.items()
                    if k not in ignore and v is not None and (k != "route_extra" or v)})
    # Legacy automatic stripping is not the same as an explicit setting.
    # Only use it when the actual removal record survived.
    removed = contact.get("removed_h_ids")
    if isinstance(removed, list):
        key["removed_h_count"] = len(removed)
    if "electrode.strip_thiol_h" not in key:
        if not isinstance(removed, list):
            missing.append("electrode.strip_thiol_h")
        else:
            key["electrode.strip_thiol_h"] = "observed_only"
    if params["axis"] not in ("isomer", "length"):
        key["molecule_sha256"] = source.get("molecule_sha256")
    engine = key.get("molecule.opt_engine")
    for field in (("opt_functional", "opt_basis") if engine == "aims" else ("method", "basis")):
        if not key.get("molecule." + field):
            missing.append("molecule." + field)
    periodic = source["backend"] == "transiesta"
    if params["axis"] == "isomer":
        key["molecule.elements"] = _composition(root, periodic)
    if periodic:
        _periodic(key, cfg, archive, state, missing)
        if "reference_planes" in params:
            # The controlled slab gap may change; layer counts and contacts must still match.
            key["siesta.contact"].pop("gap", None)
        if contact.get("contact_audit_passed") is None:
            missing.append("contact_audit_passed")
    else:
        _cluster(key, cfg, archive, state, missing)
    source["files"].extend(archive.info["files"])
    for side, c in contact["sides"].items():
        actual, intended = c["achieved"], c["intended"]
        fields = {k: c.get(k) for k in ("metal_element", "anchor_element", "original_anchor_id")}
        fields.update({k: actual.get(k) for k in ("coordination", "coordination_cutoff_A", "nearest_distance_A")})
        fields["anchor_fixed"] = c["constraints"].get("anchor_fixed")
        fields["constraints"] = c["constraints"]
        if c["anchor_element"] == "S":
            fields["anchor_chemistry"] = c["anchor_chemistry"]
        else:
            # B1 does not infer non-S chemistry. Do not equate unrelated N anchors.
            fields["anchor_identity"] = [source.get("molecule_sha256"), c["original_anchor_id"]]
        if periodic:
            fields.update(site=actual.get("site"), intended_site=intended.get("site"),
                          motif=intended.get("motif"), height_A=intended.get("height_A"))
        else:
            fields.update(distance_A=intended.get("distance_A"),
                          nearest_is_tip=actual["nearest_metal_id"] == intended["tip_id"])
        key.update({f"{side}.{k}": v for k, v in fields.items()})
    missing.extend(k for k, v in key.items() if v is None or v == "unknown" or v == "")
    for var in params.get("contact_variables", []):
        side, field = var.split(".")
        if var not in key:
            missing.append(var)
        key.pop(var, None)
        key.pop(f"{side}.configured.{field}", None)
        if field == "site":
            key.pop(f"{side}.intended_site", None)
    if "contact_tolerance_A" not in params and any(k.endswith(".nearest_distance_A") for k in key):
        missing.append("contact_tolerance_A")
    return key, sorted(set(missing))


def matched_key(source, member):
    key = source["protocol"].copy()
    if "anchor_ids" in member:
        if member["anchor_ids"] != [key.get(f"{s}.original_anchor_id") for s in SIDES]:
            raise InputError("identity_conflict", "anchor_ids 与归档原分子左右编号不符")
        for side in SIDES:
            key[f"{side}.original_anchor_id"] = "explicit_mapping"
    return key


def differences(candidate, reference, tolerance):
    fields = []
    for field in candidate.keys() | reference.keys():
        a, b = candidate.get(field), reference.get(field)
        if a == b:
            continue
        if (field.endswith(".nearest_distance_A") and tolerance is not None and a is not None and b is not None
                and tolerance > 0 and abs(a - b) <= tolerance + 1e-12):
            continue
        fields.append(field)
    return sorted(fields)


def signature(key):
    return sha256_text(canonical_json(key))
