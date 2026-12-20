"""Stage-local SIESTA solver, Slurm allocation and runtime evidence."""
from __future__ import annotations

import json
from pathlib import Path
import re

from ..errors import ConfigError, StageError
from ..slurm import gres_line


DIAGONAL = ("molecule_opt", "siesta_electrode", "siesta_junction_relax", "transiesta_scf")
COMPUTE = (*DIAGONAL, "molecule_dscf", "tbtrans_te")


def validate_resources(resources):
    if not isinstance(resources, dict):
        raise ConfigError("siesta.stage_resources must be a stage mapping")
    for name, options in resources.items():
        prefix = f"siesta.stage_resources.{name}"
        if name not in COMPUTE or not isinstance(options, dict):
            raise ConfigError(f"invalid {prefix}")
        if set(options) - {"ntasks", "gres", "mem", "time_limit", "partition", "bind", "solver"}:
            raise ConfigError(f"unknown option in {prefix}")
        n = options.get("ntasks", 1)
        if type(n) is not int or n < 1:
            raise ConfigError(f"{prefix}.ntasks must be a positive integer")
        for key in ("mem", "time_limit", "partition"):
            if key in options and (not isinstance(options[key], str) or
                                   not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_:,.+-]*", options[key])):
                raise ConfigError(f"invalid {prefix}.{key}")
        if "solver" in options and (name not in DIAGONAL or
                                    options["solver"] not in ("dc", "elpa-cpu", "elpa-gpu")):
            raise ConfigError(f"invalid {prefix}.solver")
        gpu = options.get("solver") == "elpa-gpu"
        if "gres" in options:
            gres = options["gres"]
            if (gpu and (not isinstance(gres, str) or not re.fullmatch(r"gpu:(?:[\w.-]+:)?1", gres))
                    or not gpu and gres not in (None, "gpu:0")):
                raise ConfigError(f"{prefix}.gres must match the solver (elpa-gpu needs one GPU)")
        if options.get("bind", "none") not in (("none", "compact", "gpu-local") if gpu
                                               else ("none", "compact")):
            raise ConfigError(f"invalid {prefix}.bind")


def resource_profile(settings):
    profile = settings.get("resource_profile")
    if "resource_profile" in settings and profile not in ("standard", "single-gpu"):
        raise ConfigError("siesta.resource_profile must be standard or single-gpu")
    return profile


def resources(config, name):
    cluster = config.cluster
    settings = getattr(config, "siesta", {})
    overrides = settings.get("stage_resources", {})
    validate_resources(overrides)
    options = overrides.get(name, {})
    solver = options.get("solver")
    profile = resource_profile(settings)
    gpu_cluster = profile == "single-gpu"
    gres = cluster.gres
    ranks = options.get("ntasks", cluster.ntasks)
    # Only this stage, allocation and node family were benchmarked. An explicit
    # CPU request (including a null GRES override) must take precedence.
    if (name == "siesta_junction_relax" and not solver
            and ranks in (None, 4) and "gres" not in options and gres == "gpu:1"
            and not settings.get("reuse_relax_from")
            and not settings.get("fixed_geometry_from")):
        if profile is None:
            raise ConfigError("siesta_junction_relax: set siesta.resource_profile "
                              "(standard or single-gpu) or an explicit stage solver; "
                              "SSH names no longer select GPU execution")
        if gpu_cluster:
            solver, ranks = "elpa-gpu", 4
    gpu = solver == "elpa-gpu"
    if gpu:
        gres = options.get("gres", gres or "gpu:1")
        if not re.fullmatch(r"gpu:(?:[\w.-]+:)?1", gres):
            raise ConfigError(f"{name}: elpa-gpu requires a single GPU allocation")
    else:
        # Match the project-wide CPU default and support clusters without GRES.
        gres = options.get("gres", gres)
        if gres and gres.startswith("gpu:"):
            if not re.fullmatch(r"gpu:(?:[\w.-]+:)?[0-9]+", gres):
                raise ConfigError(f"{name}: invalid GPU request")
            gres = None
        gres = gres_line(gres).removeprefix("--gres=") or None
    return dict(ntasks=ranks or 1, gres=gres,
                partition=options.get("partition", cluster.partition),
                mem=options.get("mem", cluster.mem), time_limit=options.get("time_limit", cluster.time_limit),
                solver=solver, bind=options.get("bind", "gpu-local" if gpu else
                                               "compact" if gpu_cluster or options else "none"))


def solver_lines(solver):
    if not solver:
        return []
    algorithm = "Divide-and-Conquer" if solver == "dc" else "ELPA-2stage"
    return [f"Diag.Algorithm {algorithm}", f"Diag.ELPA.GPU {str(solver == 'elpa-gpu').lower()}",
            "Diag.BlockSize 64", "Diag.ParallelOverK false"]


def runtime_command(command, spec):
    """Embed the standalone runner so compute nodes only need Python's stdlib."""
    program = Path(__file__).with_name("_runtime.py").read_text(encoding="utf-8")
    return (f"python3 - {spec['solver'] or 'native'} {spec['bind']} {spec['ntasks']} "
            f"{command} <<'SMJ_RUNTIME_PY'\n{program}\nSMJ_RUNTIME_PY")


def read_runtime(log, solver, ranks):
    records = re.findall(r"^SMJ_RUNTIME (.+)$", log, re.M)
    try:
        record = json.loads(records[0]) if len(records) == 1 else {}
        gpu = solver == "elpa-gpu"
        expected = "D&C" if solver == "dc" else "ELPA-2stage"
        algorithms = re.findall(r"^diag: Algorithm\s*=\s*(\S+)", log, re.M)
        if (not isinstance(record, dict) or record.get("solver") != solver
                or any(value != expected for value in algorithms)
                or record.get("algorithm") != expected
                or record.get("gpu") is not gpu or type(record.get("ranks")) is not int
                or record.get("ranks") != ranks
                or (gpu and (not str(record.get("gpu_uuid")).startswith("GPU-")
                             or type(record.get("gpu_util")) is not int
                             or type(record.get("gpu_mib")) is not int
                             or not 0 < record.get("gpu_util", 0) <= 100
                             or not record.get("gpu_mib", 0) > 0))):
            raise ValueError("solver, rank count or GPU activity mismatch")
    except (TypeError, ValueError) as exc:
        raise StageError(f"SIESTA runtime verification failed: {exc}") from exc
    return record
