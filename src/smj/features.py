"""C1: observations on a linear, zero-bias spectrum, not mechanism assignments."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import __version__, feature_input
from .junction.landauer import minus_fermi_derivative, trapz
from .response import L0_FLOOR
from .siesta.io import dump


MIN_SAMPLES = 5
UNITS = {**dict.fromkeys(("energy_eV", "start_eV", "end_eV", "local_step_eV", "low_eV", "high_eV",
                         "requested_low_eV", "requested_high_eV",
                         "center_eV", "epsilon_eV", "peak_eV", "dip_eV", "spacing_eV", "delta_mu_eV"), "eV"),
         **dict.fromkeys(("A", "T_minus", "T_plus", "transmission", "T_peak", "T_dip", "contrast",
                          "L0_full", "L0_window", "L0_fraction"), "1"), "temperature_K": "K"}


def _parameters(windows, center, epsilon):
    try:
        bounds = set()
        for window in windows:
            lo, hi = map(float, window.split(",") if isinstance(window, str) else window)
            if not math.isfinite(hi - lo) or lo >= hi:
                raise ValueError
            bounds.add((lo, hi))
        if not bounds:
            raise ValueError
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError("--window-ev 需要两个递增的有限边界，例如 --window-ev=-0.5,0.5") from exc
    intervals = [list(pair) for pair in sorted(bounds)]
    if center is not None or epsilon is not None:
        try:
            center, epsilon = float(center), float(epsilon)
            if not (-math.inf < center - epsilon < center < center + epsilon < math.inf):
                raise ValueError
        except (ValueError, TypeError, OverflowError) as exc:
            raise ValueError("需同时给定有限的 --center-ev 和可分辨的正值 --epsilon-ev") from exc
    return dict(windows_eV=intervals, energy_reference="E-E_F [eV]", center_eV=center, epsilon_eV=epsilon,
                center_basis=None if center is None else "user specified relative to original E_F",
                interpolation="linear transmission; no extrapolation", denominator_floor=L0_FLOOR,
                plateau_tolerance=0., min_samples=MIN_SAMPLES, min_separation_steps=2,
                pairing="mutual nearest adjacent; within one local step is ambiguous",
                index_basis="zero-based numeric data rows before sorting; excludes headers and comments",
                integration="clip original trapezoids of transmission times -df/dE; raw L0 per spin",
                window_policy="independent; never sum overlapping windows",
                overlapping_windows=any(a[1] > b[0] for a, b in zip(intervals, intervals[1:])))


def _asymmetry(e, t, p):
    center, epsilon = p["center_eV"], p["epsilon_eV"]
    row = dict(center_eV=center, epsilon_eV=epsilon, T_minus=None, T_plus=None, A=None,
               minus_method=None, plus_method=None, asymmetry_status="not_requested")
    if center is None:
        return row, []
    row["asymmetry_status"] = "unavailable"
    for sign, x in (("minus", center-epsilon), ("plus", center+epsilon)):
        if e[0] <= x <= e[-1]:
            row["T_" + sign] = float(np.interp(x, e, t))
            row[sign + "_method"] = "sampled" if np.any(e == x) else "linear interpolation"
    a, b = row["T_minus"], row["T_plus"]
    if a is None or b is None:
        return row, ["asymmetry_out_of_range"]
    if a + b <= L0_FLOOR:
        return row, ["unresolved_sum"]
    # Scale first to avoid overflow in a+b for large finite inputs.
    a, b = a/max(a, b), b/max(a, b)
    row.update(A=(b-a)/(a+b), asymmetry_status="ok")
    return row, []


def _extrema(e, t, indices, first, stop, key):
    """Group exactly equal samples. Never invent a turning point by interpolation."""
    changes = (np.flatnonzero(np.diff(t[first:stop])) + first + 1).tolist()
    if not changes:
        return []
    result = []
    for a, b in zip([first, *changes], [*changes, stop]):
        left = None if a == first else t[a] > t[a-1]
        right = None if b == stop else t[a] > t[b]
        boundary = left is None or right is None
        if not boundary and left != right:
            continue
        kind = "peak" if (right if left is None else left) else "dip"
        step = np.diff(e[max(first, a-1):min(stop, b+1)]).max()
        result.append(dict(**key, kind="boundary" if boundary else kind, candidate_kind=kind,
                           energy_eV=float(e[a]/2 + e[b-1]/2), transmission=float(t[a]),
                           start_eV=float(e[a]), end_eV=float(e[b-1]), local_step_eV=float(step),
                           start_index=a, end_index=b-1, original_indices=indices[a:b],
                           status="partial" if boundary else "ok",
                           reason_codes=["window_boundary"] if boundary else []))
    inside = result[1:-1]
    for i, item in enumerate(inside):
        if (stop-first < MIN_SAMPLES or (i and item["start_index"] - inside[i-1]["end_index"] < 2)
                or (i+1 < len(inside) and inside[i+1]["start_index"] - item["end_index"] < 2)):
            item.update(status="partial", reason_codes=["undersampled"])
    return result


def _pairs(candidates, key):
    """Keep both alternatives for ambiguous neighbours. Never jump over an extremum."""
    distances = [b["energy_eV"]-a["energy_eV"] for a, b in zip(candidates, candidates[1:])]
    for i, (a, b) in enumerate(zip(candidates, candidates[1:])):
        peak, dip = (a, b) if a["kind"] == "peak" else (b, a)
        row = dict(**key, peak_eV=peak["energy_eV"], dip_eV=dip["energy_eV"],
                   T_peak=peak["transmission"], T_dip=dip["transmission"],
                   spacing_eV=None, contrast=None, status="unavailable", reason_codes=[])
        reasons = row["reason_codes"]
        if a["reason_codes"] or b["reason_codes"]:
            reasons.append("undersampled")
        for j in (i-1, i+1):
            if 0 <= j < len(distances):
                tol = max(c["local_step_eV"] for c in candidates[min(i, j):max(i, j)+2])
                if abs(distances[i]-distances[j]) <= tol:
                    reasons.append("ambiguous_neighbors")
                elif distances[i] > distances[j]:
                    reasons.append("not_mutual_nearest")
        if not reasons:
            row.update(spacing_eV=distances[i], status="ok")
            if row["T_dip"] <= L0_FLOOR:
                reasons.append("unresolved_dip")
            elif not math.isfinite(row["T_peak"] / row["T_dip"]):
                reasons.append("contrast_overflow")
            else:
                row["contrast"] = row["T_peak"] / row["T_dip"]
            if reasons:
                row["status"] = "partial"
        row["reason_codes"] = sorted(set(reasons))
        yield row


def _intervals(data, e, t, indices, key):
    for i, (low, high) in enumerate(data["parameters"]["windows_eV"]):
        base = dict(**key, window_id=i)
        lo, hi = max(low, float(e[0])), min(high, float(e[-1]))
        first, stop = int(e.searchsorted(lo)), int(e.searchsorted(hi, side="right"))
        reasons = []
        if lo >= hi:
            lo = hi = None
            reasons.append("window_out_of_range")
        elif lo != low or hi != high:
            reasons.append("window_clipped")
        if lo is not None and stop-first < MIN_SAMPLES:
            reasons.append("undersampled")
        extrema = _extrema(e, t, indices, first, stop, base)
        pairs = list(_pairs(extrema[1:-1], base))
        data["extrema"].extend(extrema)
        data["pairs"].extend(pairs)
        if any("undersampled" in r["reason_codes"] for r in extrema) and "undersampled" not in reasons:
            reasons.append("undersampled")
        reasons.extend(sorted({c for r in pairs for c in r["reason_codes"]
                               if c not in ("not_mutual_nearest", "undersampled")}))
        interval = dict(**base, requested_low_eV=low, requested_high_eV=high, low_eV=lo, high_eV=hi,
                        sample_count=stop-first, interior_candidates=len(extrema[1:-1]),
                        status="unavailable" if lo is None else "partial" if reasons else "ok",
                        reason_codes=reasons)
        data["intervals"].append(interval)
        yield interval


def _thermal(e, t, point, intervals):
    """Cut the sampled integrand, not τ and the Fermi kernel independently."""
    temp, delta, full = point["temperature_K"], point["delta_mu_eV"], point["L0"]
    if full is not None:
        y = t * [minus_fermi_derivative(x, temp) for x in (e-delta).tolist()]
    for interval in intervals:
        lo, hi = interval["low_eV"], interval["high_eV"]
        reasons = [c for c in interval["reason_codes"] if c.startswith("window_")]
        value = fraction = None
        if full is None:
            reasons.extend(point["reason_codes"] or ["missing_L0"])
        elif lo is not None:
            if lo == e[0] and hi == e[-1]:
                value = full
            else:
                cut = np.r_[lo, e[(e > lo) & (e < hi)], hi]
                value = trapz(np.interp(cut, e, y).tolist(), cut.tolist())
            if full <= L0_FLOOR:
                reasons.append("unresolved_L0")
            else:
                fraction = value/full
        yield dict(interval, temperature_K=temp, delta_mu_eV=delta, L0_full=full, L0_window=value,
                   L0_fraction=fraction, check_flags=point["check_flags"], response_reasons=point["reason_codes"],
                   status="unavailable" if value is None else "partial" if reasons else "ok", reason_codes=reasons)


def build_features(path, windows, *, center_ev=None, epsilon_ev=None, response_sha256=None, series=None):
    p = _parameters(windows, center_ev, epsilon_ev)
    data = dict(schema="smj.features.v1", tool_version=__version__, parameters=p, units=UNITS,
                rows=[], intervals=[], extrema=[], pairs=[], windows=[], curves=[])
    usable = set()
    for source, spectrum, points, member, errors in feature_input.bind(data, path, response_sha256, series):
        sid = source["source_id"]
        base = dict(source_id=sid, group_id=member and member["group_id"], member_id=member and member["member_id"],
                    job_id=source["job_id"], backend=source["backend"], original_verdict=source["original_verdict"])
        if spectrum is None:
            missing = source["status"] == "unavailable" and not source.get("energy_reference")
            data["rows"].append(dict(**base, channel=None, center_eV=p["center_eV"], epsilon_eV=p["epsilon_eV"],
                                     T_minus=None, T_plus=None, minus_method=None, plus_method=None,
                                     A=None, asymmetry_status="unavailable",
                                     status="unavailable" if missing else "invalid", reason_codes=errors))
            continue
        e = spectrum.energy_eV
        indices = spectrum.original_indices or list(range(len(e)))
        for channel, t in spectrum.signals().items():
            conditions = [r for r in points if r["channel"] == channel]
            if not conditions:
                continue
            key = dict(**base, channel=channel)
            shape, reasons = _asymmetry(e, t, p)
            intervals = list(_intervals(data, e, t, indices, key))
            windows_out = [r for point in conditions for r in _thermal(e, t, point, intervals)]
            data["windows"].extend(windows_out)
            data["curves"].append(dict(**key, energy_eV=e.tolist(), transmission=t.tolist()))
            if source["hash_status"] != "verified":
                reasons.append("unverified_hash")
            for row in intervals + windows_out:
                reasons.extend(row["reason_codes"])
            available = any(r["low_eV"] is not None for r in intervals)
            if available:
                usable.add(sid)
            data["rows"].append(dict(**key, **shape, reason_codes=sorted(set(reasons)),
                                     status="unavailable" if not available else "partial" if reasons else "ok"))
            for code in sorted(set(reasons)):
                if code in REASONS:
                    fields, message = REASONS[code]
                    data["issues"].append(dict(source_id=sid, channel=channel, code=code, fields=fields,
                                               reason=message, missing_files=[]))
    data["summary"] = dict(source_count=len(data["sources"]), usable_sources=len(usable),
                           unique_spectra=len({s["spectrum_sha256"] for s in data["sources"] if s["source_id"] in usable}),
                           interior_candidates=sum(r["interior_candidates"] for r in data["intervals"]),
                           resolved_pairs=sum(r["spacing_eV"] is not None for r in data["pairs"]),
                           window_count=len(data["windows"]))
    feature_input.verify(data)
    return data


REASONS = {
    "unresolved_sum": (["A"], "两侧透射之和低于数值分辨限"),
    "asymmetry_out_of_range": (["A"], "E₀±ε 超出原始谱，未外推"),
    "window_out_of_range": (["windows", "extrema"], "能窗与原谱无正宽度交集"),
    "window_clipped": (["windows", "extrema"], "仅分析能窗与原谱的交集"),
    "undersampled": (["extrema"], "能窗采样过少或相邻极值间缺少采样点"),
    "ambiguous_neighbors": (["spacing_eV", "contrast"], "相邻候选的距离差不超过局部步长，不强选配对"),
    "unresolved_dip": (["contrast"], "谷值低于数值分辨限，保留间距，不报比值"),
    "contrast_overflow": (["contrast"], "峰谷比值超出有限数值范围"),
    "unresolved_L0": (["L0_fraction"], "全谱 L₀ 低于数值分辨限"),
}


def successful(data, strict=False):
    if not data["summary"]["usable_sources"] or any(r["status"] == "invalid" for r in data["rows"]):
        return False
    if any(m["destination"] == "invalid" for m in data.get("series_members", [])):
        return False
    if not strict:
        return True
    if "series_members" not in data and any(c["requested"] and c["status"] != "passed" for c in data["checks"]):
        return False
    return (all(r["status"] == "ok" for r in data["rows"])
            and not any(w["check_flags"] for w in data["windows"])
            and all(m["destination"] == "eligible" for m in data.get("series_members", [])))


_INTERVAL = "window_id requested_low_eV requested_high_eV low_eV high_eV sample_count interior_candidates"
_COLUMNS = {
    "rows": "center_eV epsilon_eV T_minus T_plus A minus_method plus_method asymmetry_status",
    "intervals": _INTERVAL,
    "windows": _INTERVAL + " temperature_K delta_mu_eV L0_full L0_window L0_fraction check_flags response_reasons",
    "pairs": "window_id peak_eV dip_eV T_peak T_dip spacing_eV contrast",
    "extrema": ("window_id kind candidate_kind energy_eV transmission start_eV end_eV local_step_eV "
                "start_index end_index original_indices"),
}


def _write_table(bundle, name, records):
    keys = ["source_id", "job_id", "backend", "original_verdict", "group_id", "member_id", "channel",
            *_COLUMNS[name].split(), "status", "reason_codes"]
    path = bundle / f"{name}.csv"
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, keys)
        writer.writeheader()
        for row in records:
            writer.writerow({k: json.dumps(v, ensure_ascii=False, allow_nan=False) if isinstance(v, list) else v
                             for k, v in row.items()})
    with path.open(encoding="utf-8-sig", newline="") as stream:
        if sum(1 for _ in csv.DictReader(stream)) != len(records):
            raise ValueError(f"{name}.csv 行数校验失败")


def export(data, out, *, plot=False):
    target = Path(out).resolve()
    roots = {Path(s["run_dir"]).resolve() for s in data["sources"] + data.get("series_sources", []) if s["run_dir"]}
    for check in data["checks"]:
        roots.update(Path(p).resolve() for p in check.get("endpoints", {}).values())
        roots.update(Path(s["run_dir"]).resolve() for s in check.get("sources", {}).values())
    if any(target.is_relative_to(root) for root in roots):
        raise ValueError(f"--out 不能位于输入运行目录中：{target}")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ValueError(f"--out 必须是新目录或空目录：{target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".smj-features-", dir=target.parent) as temp:
        bundle = Path(temp) / "bundle"
        bundle.mkdir()
        doc = dump(bundle / "features.json", data)
        for name in _COLUMNS:
            _write_table(bundle, name, data[name])
        if plot and data["curves"]:
            from .feature_plot import plot_features
            plot_features(data, bundle)
        if json.loads(doc.read_bytes()) != data:
            raise ValueError("features.json 写入校验失败")
        feature_input.verify(data)
        if target.exists():
            target.rmdir()
        bundle.rename(target)
    return target
