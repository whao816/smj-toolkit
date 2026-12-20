"""Frozen-spectrum grids, Fermi-kernel diagnostics and transverse contributions."""
from __future__ import annotations

import math

import numpy as np

from .junction.criteria import MIN_QUADRATURE_RATIO, MIN_THERMAL_COVERAGE
from .junction.landauer import KB_EV_PER_K, minus_fermi_derivative, trapz


def axis(values, option):
    """Accept CLI comma lists and Python iterables; normalize signed zero and order."""
    if isinstance(values, str):
        values = values.split(",")
    try:
        numbers = {float(v) for v in values}
        if not numbers or not all(map(math.isfinite, numbers)):
            raise ValueError
        if option == "--temperatures-k" and min(numbers) < 0:
            raise ValueError
    except (ValueError, TypeError, OverflowError) as exc:
        constraint = "有限非负温度" if option == "--temperatures-k" else "有限能量偏移"
        raise ValueError(f"{option} 需要以逗号分隔的{constraint}") from exc
    return sorted(0. if v == 0 else v for v in numbers)


def kernel_checks(energy, temperature, weights):
    """Test coverage and resolution of |x| and x² kernels, not convergence of τ.

    With y=x/kBT the derivative kernel is <= exp(-|y|). The integrated
    one-sided tails are bounded by (a+1)exp(-a) and (a²+2a+2)exp(-a).
    Using absolute first moments prevents cancellation between the two tails.
    """
    def tail(a, order):
        if a > 100:
            return 0.
        polynomial = a + 1 if order == 1 else a*a + 2*a + 2
        return polynomial * math.exp(-a)

    checks = []
    kbt = KB_EV_PER_K * temperature
    for order, full, metric in ((1, 2 * math.log(2), "L1_eV"), (2, math.pi**2 / 3, "L2_eV2")):
        observed, status = None, "not_assessed"
        if weights is not None:
            lost = sum(tail(abs(e) / kbt, order) for e in (energy[0], energy[-1]))
            lower = max(0., 1 - lost / full)
            terms = [(abs(e) / kbt)**order * w if w else 0. for e, w in zip(energy, weights)]
            ratio = trapz(terms, energy) / full
            observed = dict(coverage_lower_bound=lower, sampled_over_full=ratio)
            ok = lower >= MIN_THERMAL_COVERAGE and abs(ratio - 1) <= 1 - MIN_QUADRATURE_RATIO
            status = "passed" if ok else "failed"
        checks.append(dict(axis=f"L{order}_kernel", metric=metric, status=status, observed=observed,
                           requested=False, tolerance=dict(minimum_coverage=MIN_THERMAL_COVERAGE,
                                                          abs_ratio_minus_one=1 - MIN_QUADRATURE_RATIO),
                           reason="仅检验费米核的截断与采样，不判定实际透射谱收敛"))
    return checks


K_FIELDS = ("source_id", "temperature_K", "delta_mu_eV", "k_index", "kx", "ky", "kz", "weight",
            "channel", "L0_unweighted", "L0_weighted", "G_over_G0_contribution")


def k_contributions(spectrum, records):
    """Return one line per physical channel and k, with spin weight only in G/G0."""
    data = spectrum.k_data
    total = records[0]
    if data is None or total["G_over_G0"] is None:
        return []
    temp, mu = total["temperature_K"], total["delta_mu_eV"]
    energy = spectrum.energy_eV
    if temp > 0:
        w = np.array([minus_fermi_derivative(x, temp) for x in (energy - mu).tolist()])
        # Trapezoidal nodal weights on the actual (possibly nonuniform) mesh.
        widths = np.diff(energy)
        w *= .5 * (np.r_[0., widths] + np.r_[widths, 0.])
    channels = records if len(data.channels) == 1 else records[1:]
    rows = []
    for channel, raw in zip(channels, data.channels):
        l0 = raw @ w if temp > 0 else [np.interp(mu, energy, curve) for curve in raw]
        for index, (point, weight, value) in enumerate(zip(data.coordinates, data.weights, l0)):
            weighted = float(value) * weight
            rows.append(dict(source_id=total["source_id"], temperature_K=temp, delta_mu_eV=mu,
                             k_index=index, kx=point[0], ky=point[1], kz=point[2], weight=weight,
                             channel=channel["channel"], L0_unweighted=float(value),
                             L0_weighted=weighted, G_over_G0_contribution=weighted / len(data.channels)))
    for record in records:
        reconstructed = math.fsum(r["G_over_G0_contribution"] for r in rows
                                  if record["channel"] in ("total", r["channel"]))
        if not math.isclose(reconstructed, record["G_over_G0"], abs_tol=1e-12, rel_tol=1e-8):
            raise ValueError("逐 k 电导贡献之和不能复现归一谱电导")
    return rows
