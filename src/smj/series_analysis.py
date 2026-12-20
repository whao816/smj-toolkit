"""B3 comparisons on already verified B2 groups. Never pool protocol strata."""
from __future__ import annotations

from collections import defaultdict
import math

from .response import L0_FLOOR
from .series_protocol import signature

RANK_TOL = 1e-12


def _unusable(row):
    if row["destination"] != "eligible":
        return row["destination"]
    g = row["G_over_G0"]
    if g is None or g <= 0:
        return "nonpositive_conductance" if g is not None else "missing_conductance"
    if g <= L0_FLOOR:
        return "unresolved_conductance"
    return None


def _family(group, a, b):
    """A change of method, anchor chemistry or molecular identity is not a contact inversion."""
    contact = {"site", "intended_site", "motif", "height_A", "coordination", "nearest_distance_A",
               "distance_A", "tip_direction", "nearest_is_tip"}
    invariant = {}
    for k, v in group["protocol"].items():
        side, _, field = k.partition(".")
        if side in ("left", "right") and field.removeprefix("configured.") in contact:
            continue
        invariant[k] = v
    return signature([invariant, group["original_verdict"], group["evidence_scope"],
                      a["molecule_sha256"], b["molecule_sha256"]])


def _pairs(data):
    direction = data["parameters"]["pair"]
    groups = {g["group_id"]: g for g in data["groups"]}
    bins, families = defaultdict(list), defaultdict(list)
    for row in data["rows"]:
        bins[row["pair_id"], row["group_id"]].append(row)
    # A single candidate layer with an excluded endpoint is one failed
    # comparison, not two independently missing pairs. Never choose among layers.
    for pid, gid in list(bins):
        if gid is not None:
            continue
        layers = [k for k in bins if k[0] == pid and k[1] is not None]
        if len(layers) == 1:
            bins[layers[0]].extend(bins.pop((pid, None)))
    pairs = []
    for (pid, gid), rows in sorted(bins.items(), key=lambda x: (x[0][0], x[0][1] or "")):
        reasons, ends = [], {}
        item = dict(pair_id=pid, group_id=gid, family_id=None, **direction,
                    member_ids=[r["member_id"] for r in rows], ratio=None, delta_log10=None,
                    status="unavailable", reason_codes=reasons)
        for role, value in direction.items():
            candidates = [r for r in rows if r["value"] == value]
            r = candidates[0] if len(candidates) == 1 else None
            item[role + "_member_id"] = r["member_id"] if r else None
            item[role + "_source_id"] = r["source_id"] if r else None
            item[role + "_G_over_G0"] = r["G_over_G0"] if r else None
            if not r:
                reasons.append(("duplicate_" if candidates else "missing_") + role)
            elif (code := _unusable(r)):
                reasons.append(role + "_" + code)
            else:
                ends[role] = r
        if not reasons:
            a, b = ends["numerator"], ends["denominator"]
            ga, gb = a["G_over_G0"], b["G_over_G0"]
            if a["geometry_sha256"] == b["geometry_sha256"] and a["molecule_sha256"] == b["molecule_sha256"]:
                reasons.append("indistinguishable_endpoints")
            elif not math.isfinite(ga / gb) or ga / gb == 0:
                reasons.append("ratio_out_of_range")
            else:
                family = _family(groups[gid], a, b)
                item.update(family_id=family, ratio=ga / gb, delta_log10=math.log10(ga)-math.log10(gb),
                            status="ok")
                families[family].append(item)
        pairs.append(item)
    comparisons = []
    for family, items in sorted(families.items()):
        ids = sorted({x["group_id"] for x in items})
        signs = defaultdict(set)
        for x in items:
            delta = x["delta_log10"]
            if abs(delta) > RANK_TOL:
                signs[x["group_id"]].add(1 if delta > 0 else -1)
        if any(len(s) > 1 for s in signs.values()):
            conclusion = "within_layer_disagreement"
        elif len(ids) == 1:
            conclusion = "single_layer"
        elif len(set().union(*signs.values())) == 2:
            conclusion = "contact_dependent"
        else:
            conclusion = "no_reversal_observed"
        summary = dict(family_id=family, group_ids=ids, n_pairs=len(items), conclusion=conclusion)
        for role in direction:
            logs = [math.log10(x[role + "_G_over_G0"]) for x in items]
            summary[role + "_log10_span"] = max(logs) - min(logs) if len(ids) > 1 else None
        comparisons.append(summary)
    data.update(pairs=pairs, pair_comparisons=comparisons)


def _fit(group, rows, p):
    by_length, excluded = defaultdict(list), []
    for r in rows:
        if (code := _unusable(r)):
            excluded.append(dict(member_id=r["member_id"], code=code))
        else:
            by_length[r["value"]].append(r)
    points = []
    for length, peers in sorted(by_length.items()):
        mean = math.fsum(math.log(x["G_over_G0"]) for x in peers) / len(peers)
        points.append(dict(length=length, n=len(peers), member_ids=[x["member_id"] for x in peers],
                           mean_ln_G=mean, fitted_ln_G=None, residual=None))
    n, unit = len(points), p["length_unit"]
    result = dict(group_id=group, length_definition=p["length_definition"], length_unit=unit,
                  length_min=points[0]["length"] if points else None,
                  length_max=points[-1]["length"] if points else None,
                  n=sum(v["n"] for v in points), n_lengths=n, dof=None, low_dof=None,
                  beta=None, beta_unit=unit + "^-1", beta_per_nm=None, beta_per_A=None,
                  intercept=None, points=points, excluded=excluded, status="unavailable", reason_codes=[])
    if n < 3:
        result["reason_codes"].append("insufficient_lengths")
        return result
    # Center and scale on the observed interval. Weight unique lengths, not jobs.
    low = result["length_min"]
    scale = result["length_max"] - low
    xs = [(q["length"] - low) / scale for q in points]
    ys = [q["mean_ln_G"] for q in points]
    x0, y0 = math.fsum(xs)/n, math.fsum(ys)/n
    slope = math.fsum((x-x0)*(y-y0) for x, y in zip(xs, ys)) / math.fsum((x-x0)**2 for x in xs)
    beta = -slope / scale
    intercept = y0 - slope*x0 + beta*low
    per_nm = beta if unit == "nm" else beta*10 if unit != "repeat" else None
    if not all(math.isfinite(x) for x in (beta, intercept, per_nm or 0.)):
        result["reason_codes"].append("fit_out_of_range")
        return result
    for q, x, y in zip(points, xs, ys):
        pred = y0 + slope*(x-x0)
        q.update(fitted_ln_G=pred, residual=y-pred)
    result.update(beta=beta, intercept=intercept, dof=n-2, low_dof=n == 3, beta_per_nm=per_nm,
                  beta_per_A=per_nm/10 if per_nm is not None else None, status="ok")
    return result


def analyze(data):
    """Append only requested products. Comparison failures never reclassify the B2 population."""
    p = data["parameters"]
    if "pair" in p:
        name = "pairs"
        p.update(conductance_floor=L0_FLOOR, ranking_tolerance_log10=RANK_TOL)
        _pairs(data)
    elif "length_unit" in p:
        name = "fits"
        p.update(conductance_floor=L0_FLOOR, fit_model="ln(G/G0) = intercept - beta * L",
                 fit_weighting="equal weight per distinct length after mean log")
        by_group = defaultdict(list)
        for r in data["rows"]:
            if r["group_id"]:
                by_group[r["group_id"]].append(r)
        data[name] = [_fit(gid, rows, p) for gid, rows in sorted(by_group.items())]
        if not by_group:
            data[name].append(_fit(None, data["rows"], p))
    elif "torsion_atoms" in p or "reference_planes" in p:
        from .series_structure import structure
        name = "structure"
        data[name] = structure(data)
    else:
        return
    records = data[name]
    ok = sum(x["status"] == "ok" for x in records)
    summary = dict(product=name, requested=len(records), usable=ok, rejected=len(records)-ok)
    if name == "pairs":
        comparisons = data["pair_comparisons"]
        summary["conclusion"] = (comparisons[0]["conclusion"] if len(comparisons) == 1 else
                                 "separate_families" if comparisons else "not_comparable")
    if name == "structure":
        summary.update(intervals=sum(x["previous_member_id"] is not None for x in records),
                       incomplete=any(set(x["reason_codes"]) & {"frame_gap", "slope_out_of_range"}
                                      for x in records),
                       segments=len({x["segment_id"] for x in records if x["segment_id"] is not None}))
    data["summary"]["analysis"] = summary
    messages = {"pairs": "同层同 pair_id 须各有一个可用且电导可分辨的指定端态",
                "fits": "至少需要三个不同、同定义且电导可分辨的合格长度",
                "structure": "仅在同协议且连续单调的相邻有效帧间计算斜率"}
    for item in records:
        for code in item["reason_codes"]:
            data["issues"].append(dict(code=code, member_id=item.get("member_id") or item.get("pair_id")
                                       or item["group_id"] or name, source_id=item.get("source_id"),
                                       group_id=item["group_id"], fields=[name], missing_files=[],
                                       reason=item.get("detail") or messages[name]))
