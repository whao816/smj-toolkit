"""Optional plots of exported total-channel values; no interpolation or reanalysis."""
from __future__ import annotations

from collections import defaultdict

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np


PANELS = (
    ("G_over_G0", r"$G/G_0$", 1.),
    ("S_uV_per_K", r"$S$ ($\mu$V/K)", 1.),
    ("k_e_pW_per_K", r"$K_e$ (pW/K)", 1.),
    ("power_factor_W_per_K2", r"$GS^2$ (fW/K$^2$)", 1e15),
    ("ZT_electronic", r"$ZT_e$", 1.),
    ("T_mu", r"$\tau(\mu)$", 1.),
)
TEMP = "Temperature (K)"
SHIFT = r"$\Delta\mu$ (eV)"
TEAL, ALERT = "#126D76", "#B74D24"


def _flagged(row):
    return bool(row["check_flags"] or set(row["reason_codes"]) - {"zero_temperature"})


def _label(source):
    return f"{source['backend']} / {source['job_id'] or source['source_id'][:10]}"


def _comparison(groups, path):
    fig = Figure(figsize=(10, max(2.7, .26 * len(groups) + 1.6)), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, 3, sharey=True)
    labels = []
    for index, (source, rows) in enumerate(groups):
        row = rows[0]
        warn = _flagged(row)
        labels.append(f"{_label(source)} / {row['temperature_K']:g} K" + (" *" if warn else ""))
        for axis, (key, title, _) in zip(axes, PANELS):
            if row[key] is not None:
                axis.scatter(row[key], index, color=ALERT if warn else TEAL, s=25)
            axis.set_xlabel(title)
    axes[0].set_yticks(range(len(labels)), labels)
    for axis in axes:
        axis.xaxis.set_major_locator(MaxNLocator(4))
        axis.grid(axis="x", alpha=.2)
        axis.grid(axis="y", alpha=.12)
    conductances = [rows[0]["G_S"] for _, rows in groups]
    if min(conductances) > 0 and max(conductances) / min(conductances) >= 100:
        axes[0].set_xscale("log")
    axes[0].set_ylim(len(labels) - .5, -.5)
    delta = groups[0][1][0]["delta_mu_eV"]
    title = f"Electronic response  |  total channels, frozen spectrum at Δμ = {delta:g} eV"
    if any(_flagged(rows[0]) for _, rows in groups):
        title += "\n* Partial data or numerical check flagged; see response.csv"
    fig.suptitle(title, fontsize=11)
    fig.savefig(path, dpi=160)


def _scan(source, rows, path):
    # Rows are the entire ordered T × Δμ product, including unavailable cells.
    temps = sorted({r["temperature_K"] for r in rows})
    shifts = sorted({r["delta_mu_eV"] for r in rows})
    is_map = len(temps) > 1 and len(shifts) > 1
    varying_t = len(temps) > 1
    flagged = np.array([_flagged(row) for row in rows])
    fig = Figure(figsize=(12, 6.6), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(2, 3, sharex=True, sharey=is_map)
    for ax, (key, title, scale) in zip(axes.flat, PANELS):
        # None becomes NaN. Keeping its coordinate breaks curves and masks cells.
        values = np.array([r[key] for r in rows], dtype=float) * scale
        ax.set_title(title, loc="left", color="#143449", fontsize=12)
        ax.tick_params(labelsize=9)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        if is_map:
            matrix = np.ma.masked_invalid(values.reshape(len(temps), len(shifts)))
            options = {"cmap": "viridis"}
            if key == "S_uV_per_K" and matrix.count():
                limit = float(np.ma.abs(matrix).max())
                options = dict(cmap="coolwarm", vmin=-limit, vmax=limit)
            mesh = ax.pcolormesh(shifts, temps, matrix, shading="nearest", **options)
            if matrix.count():
                bar = fig.colorbar(mesh, ax=ax, pad=.025, aspect=24)
                bar.ax.tick_params(labelsize=8)
                bar.ax.yaxis.get_offset_text().set_fontsize(8)
            if ax.get_subplotspec().is_first_col():
                ax.set_ylabel(TEMP)
            y, x = np.nonzero((flagged & np.isfinite(values)).reshape(matrix.shape))
            if len(x):
                ax.scatter(np.take(shifts, x), np.take(temps, y), s=19, marker="x", color=ALERT)
        else:
            x = np.array(temps if varying_t else shifts)
            ax.plot(x, values, "o-", color=TEAL, ms=4, lw=1.6)
            if flagged.any():
                ax.scatter(x[flagged], values[flagged], marker="x", color=ALERT, zorder=3)
            pad = .025 * (x[-1] - x[0])
            ax.set_xlim(x[0] - pad, x[-1] + pad)
            ax.grid(alpha=.18)
            ax.spines[["right", "top"]].set_visible(False)
            ax.ticklabel_format(axis="y", useOffset=False)
        if ax.get_subplotspec().is_last_row():
            ax.set_xlabel(SHIFT if is_map or not varying_t else TEMP)
    scope = "Temperature and chemical potential" if is_map else (
        f"Temperature  ·  Δμ = {shifts[0]:g} eV" if varying_t else f"Chemical potential  ·  {temps[0]:g} K")
    fig.suptitle(f"{scope}     /     {_label(source)}", fontsize=14, color="#143449", weight="bold")
    note = "Total channel  ·  Frozen spectrum, not gate voltage  ·  Blanks indicate unavailable values"
    if flagged.any():
        note += "  ·  × flagged values; see response.csv"
    fig.supxlabel(note, fontsize=9, color="#43576A")
    fig.savefig(path, dpi=160)


def plot_response(data, directory):
    totals = defaultdict(list)
    for row in data["rows"]:
        if row["channel"] == "total":
            totals[row["source_id"]].append(row)
    groups = [(s, totals[s["source_id"]]) for s in data["sources"]
              if not s["duplicate_of"] and s["status"] in ("ok", "partial")]
    if len(groups[0][1]) == 1:
        _comparison(groups, directory / "response.png")
        return
    for index, (source, rows) in enumerate(groups, 1):
        name = "response.png" if index == 1 else f"response-{index:03d}.png"
        _scan(source, rows, directory / name)
