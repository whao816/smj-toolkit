"""Optional plots from the exported B2/B3 results; no refitting or interpolation."""
from collections import defaultdict

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from .series import JOINTS, METRICS

COLORS = ("#006d77", "#b4471b", "#4356a3", "#a33275", "#6f7025", "#5d4c77")
TITLES = (r"$G/G_0$", r"$\log_{10}(G/G_0)$", r"$S$ ($\mu$V/K)")


def label(group, metric):
    p = group["protocol"]
    sides = []
    for side in ("left", "right"):
        site = p.get(side + ".site", "tip" if p.get(side + ".nearest_is_tip") else "*")
        sides.append(f"{p[side + '.anchor_element']}:{site}/{p.get(side + '.coordination', '*')}")
    return (f"{group['group_id'][:8]} · {group['backend']} · {group['geometry_kind']} · "
            f"{group['original_verdict'] or 'not assessed'}  (n={group[metric]['n']})\n"
            f"L / R (element:site/CN)   {'   |   '.join(sides)}")


def _figure(p, title, size):
    fig = Figure(figsize=size, layout="constrained")
    FigureCanvasAgg(fig)
    fig.suptitle(f"{title}   |   {p['axis']}   ·   {p['temperature_K']:g} K   ·   "
                 f"Δμ = {p['delta_mu_eV']:g} eV   ·   total channel\n"
                 "Static samples, unweighted   /   verdict refers to the original archive only", fontsize=11)
    return fig


def plot_series(data, folder):
    groups, p = data["groups"], data["parameters"]
    count = len(groups)
    fig = _figure(p, "Marginal distributions", (11, max(4.5, 2.8 + .5 * count)))
    for ax, metric, title in zip(fig.subplots(1, 3), METRICS, TITLES):
        labels = []
        for i, g in enumerate(groups):
            d, color = g[metric], COLORS[i % len(COLORS)]
            labels.append(f"{g['group_id'][:8]}  n={d['n']}")
            if d["range"]:
                ax.plot(d["range"], [i, i], color=color, alpha=.45, lw=1.5)
            if d["median"] is not None:
                ax.plot([d["q25"], d["q75"]], [i, i], color=color, alpha=.35, lw=8)
                ax.plot(d["median"], i, "|", color="#163447", ms=17, mew=2)
            ax.scatter(d["points"], [i]*d["n"], s=33, color=color, edgecolor="white", lw=.65, zorder=3)
        ax.set_yticks(range(count), labels, fontsize=8)
        ax.set_ylim(count - .5, -.5)
        ax.set_xlabel(title)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="x", alpha=.2)
    fig.supxlabel("Line: range (n ≥ 2)   ·   Band and tick: interquartile range and median (n ≥ 5)",
                  fontsize=9)
    fig.savefig(folder / "distributions.png", dpi=150)
    fig = _figure(p, "Joint distributions", (11, 5 + .41 * count))
    for ax, metric, title in zip(fig.subplots(1, 2), JOINTS, TITLES):
        for i, g in enumerate(groups):
            points = g[metric]["points"]
            ax.scatter([t[0] for t in points], [t[1] for t in points], color=COLORS[i % len(COLORS)],
                       s=40, alpha=.85, edgecolor="white", linewidth=.5, label=label(g, metric))
        if not any(g[metric]["n"] for g in groups):
            ax.text(.5, .5, "No valid pairs", ha="center", transform=ax.transAxes)
        ax.set_xlabel(title)
        ax.set_ylabel(TITLES[2])
        ax.grid(alpha=.2)
        ax.legend(loc="upper center", bbox_to_anchor=(.5, -.18), frameon=False, fontsize=8)
    fig.savefig(folder / "g-s.png", dpi=150)
    if "analysis" in data["summary"]:
        _analysis_plot(data, folder)


def _analysis_plot(data, folder):
    name = data["summary"]["analysis"]["product"]
    records = [x for x in data[name] if x["status"] == "ok"]
    if not records:
        return
    params = data["parameters"]
    if name == "pairs":
        direction = params["pair"]
        title = f"Directed pairs: {direction['numerator']} / {direction['denominator']}"
        fig = _figure(params, title, (9, max(3, 2.4+.38*len(records))))
        ax = fig.subplots()
        ax.axvline(0, color="#8094a1", lw=1)
        for i, r in enumerate(records):
            value = r["delta_log10"]
            color = COLORS[int(value < 0)]
            ax.plot([0, value], [i, i], color=color, lw=2)
            ax.scatter(value, i, color=color, s=48, zorder=3)
        ax.set_yticks(range(len(records)), [f"{x['pair_id']} · {x['group_id'][:8]}" for x in records])
        ax.set_ylim(len(records)-.5, -.5)
        ax.set_xlabel(r"$\Delta\log_{10} G$   (numerator minus denominator)")
        ax.grid(axis="x", alpha=.2)
    elif name == "fits":
        fig = _figure(params, "Length attenuation", (9, 5))
        ax = fig.subplots()
        for i, r in enumerate(records):
            x = [v["length"] for v in r["points"]]
            color = COLORS[i % len(COLORS)]
            label = (f"{r['group_id'][:8]}   β = {r['beta']:.5g} {r['beta_unit']}   "
                     f"n = {r['n_lengths']} lengths   dof = {r['dof']}")
            ax.plot(x, [v["fitted_ln_G"] for v in r["points"]], color=color, label=label)
            ax.scatter(x, [v["mean_ln_G"] for v in r["points"]], color=color, edgecolor="white", zorder=3, s=48)
        ax.set_xlabel(f"Length ({params['length_unit']})")
        ax.set_ylabel(r"Mean $\ln(G/G_0)$ per length")
        ax.legend(frameon=False)
        ax.grid(alpha=.2)
    else:
        fig = _figure(params, "Measured geometry · continuous segments", (10, 4.5))
        segments = defaultdict(list)
        for row in records:
            segments[row["segment_id"]].append(row)
        for ax, key, ylabel in zip(fig.subplots(1, 2), ("G_over_G0", "S_uV_per_K"), (TITLES[0], TITLES[2])):
            for i, points in segments.items():
                ax.plot([r["coordinate"] for r in points], [r[key] for r in points], "o-",
                        color=COLORS[(i-1) % len(COLORS)], label=f"Segment {i}", markeredgecolor="white")
            ax.set_xlabel("Dihedral (°)" if "torsion_atoms" in params else "Displacement (Å)")
            ax.set_ylabel(ylabel)
            ax.grid(alpha=.2)
            ax.legend(frameon=False, fontsize=8)
    fig.savefig(folder / (name + ".png"), dpi=150)
