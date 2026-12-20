"""C2 figures: keep transport visible when PDOS or partition evidence is absent."""
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from .response import L0_FLOOR


def _source(data, sid):
    return next(s for s in data["sources"] if s["source_id"] == sid)


def plot_evidence(data, folder):
    pdos = {p["source_id"]: p for p in data["pdos"]}
    spin = {p["source_id"]: p for p in data["spin"]}
    for transport in data["transport"]:
        sid = transport["source_id"]
        source = _source(data, sid)
        p = pdos.get(sid, {"status": "not_requested"})
        s = spin.get(sid, {"status": "not_requested"})
        fig = Figure(figsize=(9.4, 7.1), layout="constrained")
        FigureCanvasAgg(fig)
        fig.suptitle(
            f"C2 evidence · {source.get('backend')} · job {source.get('job_id')} · "
            f"original verdict={source.get('original_verdict') or 'not recorded'}",
            fontsize=12, color="#163955")
        axes = fig.subplots(3, 1, sharex=True, height_ratios=(2.2, 1.8, 1.5))
        top, mid, bottom = axes
        energy = transport["energy_eV"]
        channels = transport["channels"]
        for label, values, color in (("T total", channels["total"], "#163955"),
                                     ("T up", channels.get("up"), "#b4471b"),
                                     ("T down", channels.get("down"), "#08786d")):
            if values is not None:
                top.plot(energy, values, label=label, lw=1.5, color=color)
        top.axvline(0, color="#657686", ls=":", lw=1)
        top.set_ylabel("Transmission")
        top.set_title("T(E) and available grouped PDOS", loc="left")
        if p.get("status") == "ok":
            colours = ("#b4471b", "#08786d", "#7d3c98", "#b9770e")
            for i, group in enumerate(p["groups"]):
                name = group["name"]
                for label, channel in p.get("channels", {}).items():
                    values = channel["pdos"][name]
                    suffix = "" if label in ("mos", "closed") else f" ({label})"
                    mid.plot(p["grid_eV"], values, color=colours[i % len(colours)],
                             ls="-" if suffix == "" else "--", lw=1.2,
                             label=f"{name}{suffix}")
            mid.set_ylabel("PDOS [states/eV]")
            mid.set_title(
                f"PDOS: coefficient-square normalized; no overlap correction; σ={p['sigma_eV']:g} eV",
                loc="left", fontsize=9)
        else:
            mid.text(.02, .55, f"PDOS unavailable: {p.get('status')}",
                     transform=mid.transAxes, va="center", fontsize=10)
            mid.set_title("PDOS evidence", loc="left")
            mid.set_ylabel("not available")
        if "up" in channels and "down" in channels:
            mid2 = channels["up"]
            down = channels["down"]
            pol = [(a-b)/(a+b) if a+b > 2 * L0_FLOOR else float("nan") for a, b in zip(mid2, down)]
            bottom.plot(energy, pol, color="#7d3c98", lw=1.4, label="P(E)")
            bottom.axhline(0, color="#657686", ls=":", lw=.8)
            bottom.set_ylabel("P(E)")
        else:
            bottom.text(.02, .55, "自旋通道不足，不能计算 P(E)",
                        transform=bottom.transAxes, va="center", fontsize=10)
            bottom.set_ylabel("not available")
        partition = s.get("partition")
        if partition and partition.get("groups"):
            labels, values = [], []
            for name in ("molecule", "contact", "electrode"):
                group = partition["groups"].get(name)
                if group:
                    labels.append(name)
                    values.append(group.get("spin_moment"))
            if values:
                inset = bottom.inset_axes([.63, .18, .34, .68])
                inset.bar(labels, values, color="#5d4c77")
                inset.axhline(0, color="#657686", lw=.7)
                inset.set_title("Hirshfeld μB", fontsize=8)
                inset.tick_params(labelsize=7)
        top.legend(fontsize=8, ncol=3, frameon=False)
        if p.get("status") == "ok":
            mid.legend(fontsize=7, ncol=2, frameon=False)
        for ax in axes:
            ax.grid(axis="y", color="#dae3eb", lw=.6)
            ax.spines[["top", "right"]].set_visible(False)
        bottom.set_xlabel(r"$E-E_F$ (eV)")
        fig.savefig(folder / f"evidence-{sid[:16]}.png", dpi=160)
