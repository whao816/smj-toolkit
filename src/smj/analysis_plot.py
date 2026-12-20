"""Plots from C3's verified records, never from filenames or cached PNGs."""
from collections import defaultdict
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from .siesta.io import sha


def _axes(title, count=1):
    fig = Figure(figsize=(7.6, 3.9 if count == 1 else 6.2), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(count, squeeze=False)[:, 0]
    fig.suptitle(title, x=.07, ha="left", color="#17324a", weight="bold")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e2e9ee", lw=.7)
        ax.set_axisbelow(True)
    return axes


def plot_report(data, folder, tracking):
    (folder / "figures").mkdir()
    sections = data["sections"]
    rsp, b3, c1, ev = (sections.get(k, {}) for k in ("response", "series", "features", "evidence"))
    sources = {s["source_id"]: s for s in rsp["sources"]}
    curves = defaultdict(list)
    for c in c1.get("curves", []):
        curves[c["source_id"]].append(c)
    pdos = {r["source_id"]: r for r in ev.get("pdos", [])}
    transport = {r["source_id"]: r for r in ev.get("transport", [])}

    def save(ax, kind, ids, tables, *keys, **scope):
        fid = f"F{len(data['figures'])+1:03d}"
        path = f"figures/{fid}-{kind}.png"
        ax.figure.savefig(folder / path, dpi=150)
        spectra, refs = [], ["response", *keys]
        for sid in ids:
            s = sources[sid]
            file = s["spectrum_file"]
            refs.append(f"raw:{sid}:{file}")
            spectra.append(dict(source_id=sid, path=str(Path(s["run_dir"]) / file),
                                sha256=s["spectrum_sha256"], job_id=s["job_id"]))
        data["figures"].append(dict(figure_id=fid, path=path, kind=kind, source_ids=ids, spectra=spectra,
                                    evidence_ids=refs, job_ids=[s["job_id"] for s in spectra],
                                    parameters={k: sections[k]["parameters"] for k in ("response", *keys)},
                                    table_paths=tables, sha256=sha(folder / path), **scope))

    for i, (sid, s) in enumerate(sources.items(), 1):
        if s["status"] not in ("ok", "partial"):
            continue
        title = f"R{i:02}   /   {s['backend']}   /   job {s['job_id'] or 'not recorded'}"
        if curves[sid] or sid in transport:
            p = pdos.get(sid, {})
            axes = _axes(title, 2 if p.get("status") == "ok" else 1)
            ax = axes[0]
            keys, tables = [], []
            if sid in transport:
                t = transport[sid]
                signals = [(t["energy_eV"], y, k) for k, y in t["channels"].items()]
                keys.append("evidence")
                tables.append("evidence/transport.csv")
            else:
                signals = [(c["energy_eV"], c["transmission"], c["channel"]) for c in curves[sid]]
                keys.append("features")
                tables.append("features/curves.csv")
            for x, y, name in signals:
                style = {"total": "-", "up": "--", "down": ":"}[name]
                ax.plot(x, y, ls=style, lw=1.6, label=name)
            ax.axvline(0, lw=.9, ls=":", c="#576675")
            ax.set(xlabel="E − EF (eV)", ylabel="Transmission")
            ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1., 1.))
            if len(axes) == 2:
                for name, channel in p["channels"].items():
                    for group, values in channel["pdos"].items():
                        axes[1].plot(p["grid_eV"], values, label=f"{name} / {group}")
                axes[1].set(xlabel="E − EF (eV)", ylabel="PDOS (states/eV)", xlim=ax.get_xlim(),
                            title=f"Coefficient squares, no overlap correction   /   σ = {p['sigma_eV']:g} eV")
                axes[1].legend(frameon=False, fontsize=8)
                tables.append("evidence/pdos.csv")
            save(ax, "spectrum", [sid], tables, *keys)
        else:
            points = [r for r in rsp["rows"] if r["source_id"] == sid and r["channel"] == "total"
                      and r["G_over_G0"] is not None]
            if not points:
                continue
            ax, = _axes(title)
            for t in sorted({p["temperature_K"] for p in points}):
                pts = [p for p in points if p["temperature_K"] == t]
                ax.scatter([p["delta_mu_eV"] for p in pts], [p["G_over_G0"] for p in pts], label=f"{t:g} K")
            ax.set(xlabel="Δμ (eV)", ylabel="G / G₀")
            ax.legend(frameon=False, ncol=3)
            save(ax, "response", [sid], ["response/response.csv"])

    rows = {m["member_id"]: m for m in b3.get("rows", []) if m["destination"] == "eligible"}
    for group in b3.get("groups", []):
        joint = group["G_S_joint"]
        if joint["n"]:
            gid = group["group_id"]
            ax, = _axes(f"G–S   /   group {gid[:12]}   /   n = {joint['n']}")
            ax.scatter(*zip(*joint["points"]), color="#08786d", s=44)
            ax.set(xlabel="G / G₀", ylabel="S (μV/K)")
            save(ax, "g-s", [rows[m]["source_id"] for m in joint["member_ids"]],
                 ["series/members.csv", "series/groups.csv"], "series", group_id=gid)

    segments = defaultdict(list)
    totals = {sid: c for sid, cs in curves.items() for c in cs if c["channel"] == "total"}
    for r in b3.get("structure", []):
        if r["status"] == "ok" and r["member_id"] in rows and r["source_id"] in totals:
            segments[r["group_id"], r["segment_id"]].append(r)
    for (gid, segment), members in segments.items():
        if len(members) < 2:
            continue
        members.sort(key=lambda m: m["coordinate"])
        ids = [m["source_id"] for m in members]
        unit = members[0]["coordinate_unit"]
        top, bottom = _axes(f"{b3['parameters']['axis'].title()}   /   group {gid[:12]}   /   segment {segment}", 2)
        tables = ["series/structure.csv", "features/curves.csv", "features/extrema.csv"]
        keys = ["series", "features"]
        for m in members:
            c = totals[m["source_id"]]
            line, = top.plot(c["energy_eV"], c["transmission"], lw=1.3, label=f"{m['coordinate']:.5g} {unit}")
            for e in c1["extrema"]:
                if e["source_id"] == m["source_id"] and e["channel"] == "total" and e["status"] == "ok":
                    bottom.scatter(m["coordinate"], e["energy_eV"], marker="v" if e["kind"] == "dip" else "^",
                                   color=line.get_color(), s=42, zorder=3)
        top.legend(fontsize=8, frameon=False, ncol=3)
        top.set(xlabel="E − EF (eV)", ylabel="Transmission")
        bottom.set(xlabel=f"Measured {b3['parameters']['axis']} ({unit})",
                   ylabel="Candidate E − EF (eV)", title="Resolved candidates:   ▲ peak    ▼ dip")
        if tracking:
            tables.append("tracks.csv")
            keys.append("tracking" if "tracking" in sections else "evidence")
            for track in tracking["tracks"]:
                if track["status"] == "complete" and set(track["source_ids"]) == set(ids):
                    points = track["points"]
                    bottom.plot([x["coordinate"] for x in points], [x["energy_eV"] for x in points],
                                lw=1, ls="--", color="#667784")
        save(top, "structure-spectrum", ids, tables, *keys, group_id=gid, segment_id=segment)
