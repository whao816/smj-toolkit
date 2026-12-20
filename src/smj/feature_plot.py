"""Linear spectra and independent (never stacked) thermal fractions from C1."""
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter


def _spectrum(ax, curve, row, extrema, intervals):
    # Shade the union just once even for nested windows. Markers refer to the
    # individual windows, not to a new extremum search over that union.
    spans = []
    for item in intervals:
        lo, hi = item["low_eV"], item["high_eV"]
        if lo is None:
            continue
        if spans and lo <= spans[-1][1]:
            spans[-1][1] = max(spans[-1][1], hi)
        else:
            spans.append([lo, hi])
    for i, (lo, hi) in enumerate(spans):
        ax.axvspan(lo, hi, color="#eaf3f7", label=None if i else "Search region", zorder=0)
    ax.plot(curve["energy_eV"], curve["transmission"], color="#163955", lw=1.6, label="Transmission")
    ax.axvline(0, color="#657686", ls=":", lw=1)
    # A sample may occur in several windows. Plot one mark per distinct role.
    seen, markers = set(), set()
    for item in extrema:
        kind = item["kind"]
        if kind == "boundary":
            continue
        color, marker = ("#b24416", "^") if kind == "peak" else ("#08786d", "v")
        label = kind.capitalize() if item["status"] == "ok" else "Under-sampled"
        x, y = item["energy_eV"], item["transmission"]
        if (x, y, label) in markers:
            continue
        markers.add((x, y, label))
        if item["start_eV"] != item["end_eV"]:
            ax.plot([item["start_eV"], item["end_eV"]], [y, y], color=color, lw=3)
        ax.scatter(x, y, marker=marker if item["status"] == "ok" else "x", s=45, color=color,
                   label=label if label not in seen else None, zorder=4)
        seen.add(label)
    if row["center_eV"] is not None:
        center, eps = row["center_eV"], row["epsilon_eV"]
        value = "unavailable" if row["A"] is None else f"{row['A']:+.4f}"
        ax.set_title(f"$E_0-E_F$ = {center:g} eV     ·     ε = {eps:g} eV     ·     A = {value}",
                     loc="left", fontsize=11)
        label = r"$E_0\pm\epsilon$"
        for sign, x in (("minus", center-eps), ("plus", center+eps)):
            if row["T_" + sign] is not None:
                ax.scatter(x, row["T_" + sign], s=65, facecolors="none", edgecolors="#833db1",
                           lw=1.6, zorder=5, label=label)
                label = None
    ax.set(xlabel=r"$E-E_F$ (eV)", ylabel="Transmission (linear)")
    ax.grid(axis="y", color="#dae3eb", lw=.6)
    ax.legend(fontsize=8, ncol=3)
    ax.margins(y=.12)


def _fractions(ax, windows):
    labels = []
    for i, w in enumerate(windows):
        lo, hi = w["low_eV"], w["high_eV"]
        if lo is None:
            lo, hi = w["requested_low_eV"], w["requested_high_eV"]
        note = " (clipped)" if "window_clipped" in w["reason_codes"] else ""
        labels.append(f"{w['temperature_K']:g} K   ·   {w['delta_mu_eV']:+g} eV   ·   [{lo:g}, {hi:g}]{note}")
        value = w["L0_fraction"]
        if value is not None:
            ax.barh(i, value, height=.52, color="#08786d")
            ax.text(value+.012, i, f"{value:.2%}", va="center", fontsize=9)
        else:
            ax.text(.01, i, "Unavailable: " + ", ".join(w["reason_codes"]), va="center", fontsize=9)
    ax.set_yticks(range(len(labels)), labels, fontsize=9)
    ax.set(xlim=(0, 1.16), ylim=(len(labels)-.45, -.55), xticks=[0, .25, .5, .75, 1])
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.set_title("T   ·   Δμ   ·   Window (eV)            Share of full L₀  /  independent windows",
                 fontsize=10, loc="left")
    ax.grid(axis="x", color="#dae3eb", lw=.6)
    ax.set_axisbelow(True)


def plot_features(data, folder):
    sources = {s["source_id"]: s for s in data["sources"]}
    for curve in data["curves"]:
        sid, ch = curve["source_id"], curve["channel"]
        source = sources[sid]

        def selected(key):
            return [r for r in data[key] if r["source_id"] == sid and r["channel"] == ch]

        row, = selected("rows")
        windows = selected("windows")
        flags = sorted({flag for w in windows for flag in w["check_flags"]})
        bottom = max(1., .38*len(windows))
        fig = Figure(figsize=(10, 5.3 + bottom), layout="constrained")
        FigureCanvasAgg(fig)
        title = (f"{source['backend']}   /   Job {source['job_id'] or 'unknown'}   /   {ch}   ·   "
                 f"Archive: {source['original_verdict'] or 'not recorded'}")
        fig.suptitle(title + ("\n" + ", ".join(flags) if flags else ""), fontsize=12, color="#163955")
        top, bars = fig.subplots(2, 1, height_ratios=(3.5, bottom))
        _spectrum(top, curve, row, selected("extrema"), selected("intervals"))
        _fractions(bars, windows)
        for ax in (top, bars):
            ax.spines[["top", "right"]].set_visible(False)
        fig.savefig(folder / f"features-{sid[:16]}-{ch}.png", dpi=155)
