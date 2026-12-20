"""Zero-bias electronic response on frozen spectra from collected local runs."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import __version__
from .errors import SmjError
from .junction.landauer import (KB_EV_PER_K, fermi_quadrature, minus_fermi_derivative, thermal_window,
                                transport_moments)
from .landauer_spin import channel_moments
from .response_grid import K_FIELDS, axis, k_contributions, kernel_checks
from .response_input import Archive, InputError, NEGATIVE_TOLERANCE, Spectrum, load_spectrum, verify_inputs
from .siesta import checks as evidence
from .siesta.io import dump, sha
from .siesta.spectrum import G0_S

SCHEMA = "smj.response.v1"
# L2 and L1²/L0 can cancel to within a few floating-point operations.
VARIANCE_RTOL = 8 * math.ulp(1.)
L0_FLOOR = 8 * math.ulp(1.)  # numerical guard in units of a single open mode
UNITS = {
    "temperature_K": "K", "delta_mu_eV": "eV", "nearest_energy_eV": "eV",
    "T_nearest": "1", "T_EF": "1", "T_mu": "1", "L0": "1", "L1_eV": "eV",
    "L2_eV2": "eV^2", "G_over_G0": "1", "G_S": "S", "S_uV_per_K": "uV/K",
    "k_e_pW_per_K": "pW/K", "k_e_legacy_pW_per_K": "pW/K",
    "power_factor_W_per_K2": "W/K^2", "ZT_electronic": "1",
}


def power_metrics(g_S, s_uV_per_K, k_pW_per_K, temperature_K):
    """Single-junction GS² (W/K²) and electronic-only ZT. No phonon contribution."""
    if (g_S is None or s_uV_per_K is None or g_S <= 0
            or not math.isfinite(g_S) or not math.isfinite(s_uV_per_K)):
        return None, None
    s = s_uV_per_K * 1e-6
    factor = g_S * s * s
    if not math.isfinite(factor):
        return None, None
    if (k_pW_per_K is None or not math.isfinite(k_pW_per_K) or k_pW_per_K <= 0
            or not math.isfinite(temperature_K) or temperature_K <= 0):
        return factor, None
    zt = factor * temperature_K / k_pW_per_K * 1e12
    return factor, zt if math.isfinite(zt) else None


def combine_moments(raw, temperature_K):
    """Return raw moments per spin but physical contributions in units of G0.

    The total uses averaged *moments*, not averaged S or summed open-circuit K.
    """
    if len(raw) not in (1, 2) or not math.isfinite(temperature_K) or temperature_K <= 0:
        raise ValueError("热积分需要一个或两个通道及正温度")
    total = tuple(sum(pair) / len(raw) for pair in zip(*raw))
    channels = {"total": total}
    if len(raw) == 2:
        channels.update(up=raw[0], down=raw[1])
    results = {}
    for label, (l0, l1, l2) in channels.items():
        if not all(map(math.isfinite, (l0, l1, l2))) or l0 < 0 or l2 < 0:
            raise ValueError("输运矩非有限或 L0/L2 为负")
        weight = 1. if label == "total" else .5
        g = weight * l0 * G0_S
        s = k = legacy = None
        if l0 > L0_FLOOR:
            # Use exactly the same SI conductance quantum for G and K. The old
            # AIMS helper used rounded constants for K; retain it for auditing.
            correction = (l1 / l0) * l1
            variance = l2 - correction
            if variance > VARIANCE_RTOL * max(l2, correction):
                k = G0_S * weight * variance * 1e12 / temperature_K
            try:
                old = transport_moments(weight * l0, weight * l1, weight * l2, temperature_K)
                s = old["S_uV_per_K"]
                if k is not None:
                    legacy = old["k_e_pW_per_K"]
            except ZeroDivisionError:
                # The legacy helper forms ZT via a reciprocal even for a
                # zero-variance spectrum. Its singularity must not erase S.
                s = -(l1 / l0) * 1e6 / temperature_K
            if not all(v is None or math.isfinite(v) for v in (s, k, legacy)):
                raise ValueError("热电响应超出有限数值范围")
        factor, zt = power_metrics(g, s, k, temperature_K)
        results[label] = dict(L0=l0, L1_eV=l1, L2_eV2=l2, G_over_G0=weight * l0, G_S=g,
                              S_uV_per_K=s, k_e_pW_per_K=k, k_e_legacy_pW_per_K=legacy,
                              power_factor_W_per_K2=factor, ZT_electronic=zt)
    return results


def _row(source, channel="total"):
    return {**dict.fromkeys(UNITS), "source_id": source["source_id"], "channel": channel,
            "temperature_K": source["temperature_K"], "delta_mu_eV": 0.,
            "T_EF_method": None, "T_mu_method": None, "status": "ok", "reason_codes": [],
            "check_flags": []}


def _thermal_moments(grid, channels, temperature, delta, diagnostics):
    """Evaluate one positive-T point. Do not lose other points to arithmetic overflow."""
    scale = KB_EV_PER_K * temperature
    if not 0 < scale * scale < math.inf:
        raise ArithmeticError("(kBT)² outside floating-point range")
    energy = (grid - delta).tolist()
    weights = [minus_fermi_derivative(e, temperature) for e in energy]
    pairs = list(enumerate(energy))
    diagnostics.update(thermal_window=thermal_window(pairs, temperature),
                       fermi_quadrature=fermi_quadrature(pairs, temperature),
                       kernels=kernel_checks(energy, temperature, weights))
    failed = [f"{c['axis']}_{c['status']}" for c in evidence.local_checks(None, diagnostics)
              if c["status"] in ("failed", "invalid")]
    if failed:
        return None, failed
    raw = [channel_moments(energy, col.tolist(), weights) for col in channels.T]
    return combine_moments(raw, temperature), []


def integrate(spectrum: Spectrum, temperature_K=None, delta_mu_eV=0.):
    """Move both the Fermi kernel and the moment origin. Never shift τ or extrapolate."""
    grid, t, source = spectrum.energy_eV, spectrum.channels, spectrum.source
    temperature = source["temperature_K"] if temperature_K is None else temperature_K
    if not math.isfinite(temperature) or temperature < 0 or not math.isfinite(delta_mu_eV):
        raise ValueError("温度必须非负，温度和 Δμ 必须有限")
    nearest = int(np.argmin(np.abs(grid)))
    sampled = grid[nearest] == 0.
    inside = grid[0] <= delta_mu_eV <= grid[-1]
    mu_method = "sampled" if np.any(grid == delta_mu_eV) else "linear interpolation"
    signals = spectrum.signals()
    diagnostics = {"temperature_K": temperature, "delta_mu_eV": delta_mu_eV}
    failed = []
    if inside and temperature > 0:
        try:
            moments, failed = _thermal_moments(grid, t, temperature, delta_mu_eV, diagnostics)
        except (ArithmeticError, ValueError):
            failed = ["numerical_range"]
    if "kernels" not in diagnostics:
        diagnostics["kernels"] = kernel_checks([], temperature, None)
    rows = []
    for label, signal in signals.items():
        row = _row(source, label)
        row.update(temperature_K=temperature, delta_mu_eV=delta_mu_eV,
                   T_EF=float(np.interp(0., grid, signal)), T_EF_method="sampled" if sampled else "linear interpolation",
                   T_mu=float(np.interp(delta_mu_eV, grid, signal)) if inside else None,
                   T_mu_method=mu_method if inside else None,
                   nearest_energy_eV=float(grid[nearest]), T_nearest=float(signal[nearest]))
        codes = row["reason_codes"]
        if not inside:
            codes.append("mu_out_of_range")
        elif failed:
            codes.extend(failed)
        elif temperature > 0:
            row.update(moments[label])
            if row["L0"] == 0:
                codes.append("zero_conductance")
            elif row["L0"] <= L0_FLOOR:
                codes.append("unresolved_conductance")
            elif row["ZT_electronic"] is None:
                codes.append("undefined_zt")
            for check in diagnostics["kernels"]:
                if check["status"] == "failed":
                    codes.append(check["axis"] + "_failed")
                    row[check["metric"]] = None
                    if check["metric"] == "L1_eV":
                        row["S_uV_per_K"] = row["power_factor_W_per_K2"] = None
                    row["k_e_pW_per_K"] = row["k_e_legacy_pW_per_K"] = row["ZT_electronic"] = None
        else:
            g = row["T_mu"] if label == "total" else .5 * row["T_mu"]
            row.update(G_over_G0=g, G_S=g * G0_S)
            codes.append("zero_temperature")
        if source["hash_status"] != "verified":
            codes.append("unverified_hash")
        if codes:
            row["status"] = "unavailable" if row["G_S"] is None else "partial"
        rows.append(row)
    return rows, diagnostics


def _checks(spectrum, diagnostics, requests):
    source = spectrum.source
    root = Path(source["run_dir"])
    temperature, delta = diagnostics["temperature_K"], diagnostics["delta_mu_eV"]
    original = temperature == source["temperature_K"] and delta == 0.
    if source["backend"] == "transiesta" and original:
        rows, _ = evidence.collect(root, spectrum.scf, diagnostics, requests=requests)
    else:
        rows = [r for r in evidence.local_checks(None, diagnostics) if r["axis"] != "screening"]
    rows.extend(diagnostics["kernels"])
    rows.append(dict(axis="higher_moments", metric="L1_eV,L2_eV2", status="not_assessed",
                     observed=None, tolerance=None, requested=False, reason="未独立核验高阶矩截断与求积误差"))
    for row in rows:
        row.update(source_id=source["source_id"], delta_mu_eV=delta)
        row.setdefault("temperature_K", temperature)
        if row["axis"] in ("thermal_window", "fermi_quadrature", "higher_moments", "screening",
                            "L1_kernel", "L2_kernel"):
            file = "transiesta_scf/scf.json" if row["axis"] == "screening" else source["spectrum_file"]
            row.update(file=file, evidence_sha256=next((x["sha256"] for x in source["files"]
                                                      if x["path"] == file), None))
    return rows


def _issue(source, code, reason, fields, missing=None, *, condition=None):
    scope = {} if condition is None else {key: condition[key] for key in ("temperature_K", "delta_mu_eV")}
    return dict(source_id=source["source_id"], code=code, reason=reason,
                fields=fields, missing_files=missing or [], **scope)


def _reject(source, code, message, missing=None):
    unavailable = code in ("missing_file", "not_collected", "ef_out_of_range")
    row = _row(source)
    row.update(status="unavailable" if unavailable else "invalid", reason_codes=[code])
    return [row], [], [_issue(source, code, message, ["response"], missing)], []


def _condition_issues(source, rows, checks):
    issues = []
    reasons = {"zero_conductance": "L0=0，热电比值未定义",
               "numerical_range": "该点热尺度或输运矩超出有限数值范围",
               "unresolved_conductance": "L0 低于数值分辨限，保留电导，不计算比值",
               "undefined_zt": "电子热导分母非正或无法分辨",
               "mu_out_of_range": "μ 在已采集能量网格之外，不外推",
               "zero_temperature": "0 K 仅提供单点透射和零温电导"}
    for row in rows:
        for code in row["reason_codes"]:
            if code in reasons:
                issues.append(_issue(source, code, f"{row['channel']}: {reasons[code]}",
                                     [key for key in UNITS if row[key] is None], condition=row))
    for check in checks:
        if check["status"] in ("failed", "invalid") or (check["requested"] and check["status"] != "passed"):
            flag = f"{check['axis']}_{check['status']}"
            if flag not in source["check_flags"]:
                source["check_flags"].append(flag)
            for row in rows:
                row["check_flags"].append(flag)
            issues.append(_issue(source, flag,
                                 check.get("reason") or f"{check['axis']} 未通过，不能据此声称收敛",
                                 [check["metric"]], condition=check))
    return issues


def evaluate_point(spectrum, temp, delta, requests):
    """Evaluate one archived condition, including its own (not batch-wide) evidence."""
    source = spectrum.source
    records, diagnostics = integrate(spectrum, temp, delta)
    local = _checks(spectrum, diagnostics, requests)
    issues = []
    try:
        local_k = k_contributions(spectrum, records)
    except (ValueError, ArithmeticError) as exc:
        # A failed k decomposition does not invalidate the normalized spectrum.
        local_k = []
        source.update(k_status="invalid", k_reason=str(exc))
        issues.append(_issue(source, "k_data_invalid", str(exc),
                             ["k_contributions"], condition=records[0]))
    if local_k:
        local.append(dict(axis="k_reconstruction", metric="G_over_G0", status="passed",
                          source_id=source["source_id"], temperature_K=temp, delta_mu_eV=delta,
                          observed=math.fsum(r["G_over_G0_contribution"] for r in local_k),
                          tolerance=dict(rtol=1e-8, atol=1e-12), requested=True,
                          evidence_sha256=source["metadata_sha256"]))
    issues.extend(_condition_issues(source, records, local))
    return records, local, issues, local_k


def read_archive(archive, requests, temperatures, shifts, k_resolved):
    """Return the bound spectrum alongside its A3 evidence for downstream replay."""
    source = archive.info
    rows, checks, issues, contributions = [], [], [], []
    try:
        spectrum = archive.load(k_resolved=k_resolved)
        temps = temperatures or [source["temperature_K"]]
        if k_resolved and source["k_status"] != "ok":
            issues.append(_issue(source, "k_data_" + source["k_status"], source["k_reason"],
                                 ["k_contributions"]))
        for temp in temps:
            for delta in shifts:
                records, local, messages, local_k = evaluate_point(spectrum, temp, delta, requests)
                issues.extend(messages)
                rows.extend(records)
                checks.extend(local)
                contributions.extend(local_k)
        if requests and source["backend"] == "transiesta" and (source["temperature_K"] not in temps or 0. not in shifts):
            # Keep the request visible, without borrowing its verdict for any grid point.
            for request in requests:
                reason = "归档检查只适用于原温度、Δμ=0；本次未请求该条件"
                checks.append(dict(axis=request["axis"], metric="G_over_G0", status="not_assessed",
                                   observed=None, tolerance=request["tolerance"], reason=reason, requested=True,
                                   source_id=source["source_id"], temperature_K=source["temperature_K"],
                                   delta_mu_eV=0., file=str(request["file"]),
                                   endpoints={k: str(request[k]) for k in ("refined", "reference", "variant")
                                              if k in request}))
                issues.append(_issue(source, "check_out_of_scope", reason, [request["axis"]]))
        for item in source["files"]:
            if sha(archive.root / item["path"]) != item["sha256"]:
                raise InputError("hash_mismatch", f"{item['path']} 在读取期间发生变化")
    except (OSError, SmjError, ValueError, TypeError, KeyError, AttributeError, ArithmeticError) as exc:
        source["source_id"] = archive.source_id
        if isinstance(exc, FileNotFoundError):
            return None, _reject(source, "missing_file", f"缺少输入文件：{exc.filename}", [exc.filename])
        code = exc.code if isinstance(exc, InputError) else "invalid_input"
        if code == "hash_mismatch":
            source["hash_status"] = code
        return None, _reject(source, code, f"{archive.root}: {exc}")

    if source["missing_digests"]:
        issues.append(_issue(source, "unverified_hash", "缺少采集摘要，复算未核验", source["missing_digests"]))
    if source.get("manifest_verdict") is not None and source["verdict_source"] is None:
        issues.append(_issue(source, "unbound_verdict", "旧 manifest.json 与当前采集记录不符，不沿用判定",
                             ["original_verdict"]))
    return spectrum, (rows, checks, issues, contributions)


def build_response(run_dirs, *, checks=None, temperatures_k=None, delta_mu_ev=None, k_resolved=False):
    """Read each unique run once. Never infer identity from a directory name."""
    roots = sorted({Path(path).resolve() for path in run_dirs})
    if not roots:
        raise ValueError("至少需要一个运行目录")
    temps = None if temperatures_k is None else axis(temperatures_k, "--temperatures-k")
    shifts = [0.] if delta_mu_ev is None else axis(delta_mu_ev, "--delta-mu-ev")
    requests = evidence.load_requests(checks) if checks is not None else None
    if requests is not None:
        for i, item in enumerate(requests):
            if not any(item.get(k) in roots for k in ("refined", "reference", "variant")):
                raise ValueError(f"checks[{i}]: 没有可绑定到所选运行目录的检查，请核对端点")
    parameters = dict(temperature="as_collected" if temps is None else "specified",
                      temperatures_K=temps, delta_mu_eV=shifts if delta_mu_ev is not None else 0.,
                      frozen_spectrum=True, k_resolved=k_resolved, G0_S=G0_S, L0_floor=L0_FLOOR,
                      negative_tolerance=NEGATIVE_TOLERANCE, variance_rtol=VARIANCE_RTOL)
    if requests is not None:
        parameters.update(checks=str(Path(checks).resolve()), checks_sha256=sha(checks))
    sources, rows, audit, issues, contributions = [], [], [], [], []
    groups = defaultdict(list)
    batches = {}
    for root in roots:
        selected = None if requests is None else [
            item for item in requests if root in (item.get("refined"), item.get("reference"), item.get("variant"))]
        archive = Archive(root)
        _, batch = read_archive(archive, selected, temps, shifts, k_resolved)
        source = archive.info
        sources.append(source)
        batches[source["source_id"]] = batch
        if any(r["G_over_G0"] is not None for r in batch[0]):
            groups[source["spectrum_sha256"]].append(source)

    for peers in groups.values():
        conflict = any(len({s[key] for s in peers if s[key] is not None}) > 1
                       for key in ("protocol_sha256", "molecule_sha256", "geometry_sha256"))
        first = {}
        for source in peers:
            if conflict:
                batches[source["source_id"]] = _reject(source, "identity_conflict", "同谱对应不同分子、几何或协议")
            else:
                key = source["temperature_K"] if temps is None else tuple(temps)
                source["duplicate_of"] = first.get(key)
                first.setdefault(key, source["source_id"])

    for source in sources:
        records, comparisons, messages, parts = batches[source["source_id"]]
        states = {r["status"] for r in records}
        source["status"] = records[0]["status"] if len(states) == 1 else "partial"
        if k_resolved:
            source.setdefault("k_status", "unavailable")
        contributions.extend(parts)
        rows.extend(records)
        audit.extend(comparisons)
        issues.extend(messages)
    if requests and not any(check["requested"] and check["axis"] != "k_reconstruction" for check in audit) and not any(
            s["status"] in ("invalid", "unavailable") for s in sources):
        raise ValueError("checks: 没有可绑定到所选 TranSIESTA 运行目录的检查")
    usable = [s for s in sources if s["status"] in ("ok", "partial")]
    summary = dict(source_count=len(sources), usable_sources=len(usable),
                   unique_spectra=len({s["spectrum_sha256"] for s in usable}),
                   by_status=dict(Counter(s["status"] for s in sources)))
    data = dict(schema=SCHEMA, tool_version=__version__, parameters=parameters, units=UNITS,
                sources=sources, rows=rows, checks=audit, issues=issues, summary=summary)
    if k_resolved:
        data["k_contributions"] = contributions
    return data


def successful(data, strict=False):
    """Delivery status, never a physics verdict."""
    if not data["summary"]["usable_sources"]:
        return False
    if any(i["code"] in ("identity_conflict", "hash_mismatch", "k_data_invalid") for i in data["issues"]):
        return False
    if not strict:
        return True
    if any(s.get("k_status", "ok") != "ok" for s in data["sources"]):
        return False
    return all(r["status"] == "ok" or r["reason_codes"] == ["zero_temperature"] for r in data["rows"]) and not any(
        c["status"] in ("failed", "invalid") or (c["requested"] and c["status"] != "passed")
        for c in data["checks"])


def _write_csv(data, path):
    sources = {s["source_id"]: s for s in data["sources"]}
    extra = ["run_dir", "backend", "job_id", "chain_status", "original_verdict",
             "spectrum_sha256", "hash_status", "duplicate_of"]
    if data["parameters"]["k_resolved"]:
        extra.append("k_status")
    keys = ["source_id", *extra, "channel", "T_EF_method", "T_mu_method", *UNITS,
            "status", "reason_codes", "check_flags"]
    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, keys)
        writer.writeheader()
        for row in data["rows"]:
            source = sources[row["source_id"]]
            writer.writerow({**row, **{key: source[key] for key in extra},
                             "check_flags": ";".join(row["check_flags"]),
                             "reason_codes": ";".join(row["reason_codes"])})


def export(data, out, *, plot=False):
    """Publish a validated bundle as a directory; never replace an existing report."""
    target = Path(out).resolve()
    inputs = {Path(s["run_dir"]) for s in data["sources"]}
    for check in data["checks"]:
        inputs.update(Path(p) for p in check.get("endpoints", {}).values())
        inputs.update(Path(s["run_dir"]) for s in check.get("sources", {}).values())
    if any(target.is_relative_to(root) for root in inputs):
        raise ValueError(f"--out 不能位于输入运行目录中：{target}")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ValueError(f"--out 必须是新目录或空目录：{target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".smj-response-", dir=target.parent) as temp:
        bundle = Path(temp) / "bundle"
        bundle.mkdir()
        doc = dump(bundle / "response.json", data)
        table = bundle / "response.csv"
        _write_csv(data, table)
        if "k_contributions" in data:
            k_path = bundle / "k_contributions.csv"
            with k_path.open("w", newline="", encoding="utf-8-sig") as stream:
                writer = csv.DictWriter(stream, K_FIELDS)
                writer.writeheader()
                writer.writerows(data["k_contributions"])
            with k_path.open(encoding="utf-8-sig", newline="") as stream:
                if sum(1 for _ in csv.DictReader(stream)) != len(data["k_contributions"]):
                    raise ValueError("逐 k 贡献表写入校验失败")
        if plot and data["summary"]["usable_sources"]:
            from .response_plot import plot_response

            plot_response(data, bundle)
        with table.open(encoding="utf-8-sig", newline="") as stream:
            if sum(1 for _ in csv.DictReader(stream)) != len(data["rows"]) or json.loads(doc.read_bytes()) != data:
                raise ValueError("响应表写入校验失败")
        verify_inputs(data["parameters"], data["sources"])
        evidence.verify_checks(data["checks"])
        if target.exists():
            target.rmdir()  # Windows cannot rename onto an empty directory.
        bundle.rename(target)
    return target
