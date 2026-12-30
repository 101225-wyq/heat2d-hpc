"""Regenerate the hybrid diagnostic figure directly from audited rank records."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from hybrid_report import COLUMNS, summarize

INK, BLUE, ORANGE, GREEN = "#182f48", "#286397", "#ba5720", "#007c72"
SIZES = (256, 1024, 2048, 3072)
BATCHES = ("forward", "reverse")


def plot(folder, out):
    rows = [dict(zip(COLUMNS, row)) for row in summarize(folder / "ranks.csv")]
    values = {(r["batch"], r["n"], r["ranks"], r["threads"], r["mode"]): r for r in rows}
    pairs = [(n, p) for n in SIZES for p in (2, 4)]
    labels = [f"{p}×{8//p}" for n, p in pairs]
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "font.size": 10})
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(13, 8.6))
    fig.subplots_adjust(left=.075, bottom=.122, top=.811, right=.97, wspace=.24, hspace=.57)
    fig.text(.03, .944, "Heat2D    /    Where does the hybrid solver wait?", fontsize=20, weight="bold")
    fig.text(.03, .901, "Eight pinned cores in A–C    •    MPI ranks × OpenMP threads    •    Five trials per batch    •    WSL2, Ryzen 9 8945HX", fontsize=11)
    for ax, title in zip((a,b,c,d), ("A    Speedup over the original schedule",
                                    "B    MPI call time and isolated halo exchange",
                                    "C    Waiting moves to the end of a step",
                                    "D    One rank, 3072² interior points")):
        ax.set_title(title, loc="left", weight="bold", pad=26, fontsize=12)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#ced9e3")
        ax.grid(axis="y", color="#dce4ea", lw=.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=6)
    for ax in [a,b]:
        ax.set_xticks(range(8), labels)
        ax.set_xlim(-.55, 7.55)
        for k, n in enumerate(SIZES):
            ax.text(2*k+.5, -.2, f"{n}²", ha="center", transform=ax.get_xaxis_transform(), weight="bold")
            if k % 2:
                ax.axvspan(2*k-.5, 2*k+1.5, color="#f2f6f9", zorder=-1)
    a.axhline(1, ls="--", color=INK, lw=1)
    for batch, clr, shift in zip(BATCHES, [BLUE, GREEN], [-.10, .10]):
        x = [i+shift for i in range(8)]
        ratio = [values[batch,n,p,8//p,"overlap"]["base_ratio"] for n,p in pairs]
        a.scatter(x, ratio, s=42, color=clr, label=batch.capitalize(), zorder=3)
        for var, name, col, marker in [("mpi_us", "Baseline Sendrecv", BLUE, "o"),
                                      ("halo_us", "Halo only", ORANGE, "D")]:
            y = [values[batch,n,p,8//p,"baseline"][var] for n,p in pairs]
            b.scatter(x, y, s=31, color=col, marker=marker,
                      label=name if batch=="forward" else None, zorder=3)
    a.set_ylabel("Baseline / overlap time")
    a.set_ylim(min(.90, a.get_ylim()[0])-.02, max(1.05, a.get_ylim()[1])+.02)
    b.set_yscale("log")
    b.set_ylabel("µs per exchange pair  ·  log scale")
    b.yaxis.set_major_formatter(ScalarFormatter())
    b.set_ylim(bottom=.9, top=max(b.get_ylim()[1],1200))
    for i, (mode, metric, name, clr) in enumerate([
            ("split", "ready_us", "Split · before rows", BLUE),
            ("split", "finish_us", "Split · step end", GREEN),
            ("overlap", "finish_us", "Overlap · step end", ORANGE)]):
        y = [values[batch,1024,p,8//p,mode][metric] for p in (2,4) for batch in BATCHES]
        c.bar([x+(i-1)*.24 for x in range(4)], y, width=.21, color=clr, label=name)
    c.set_xticks(range(4), ["2×4   F", "2×4   R", "4×2   F", "4×2   R"])
    c.set_ylabel("µs per step per thread  ·  1024²")
    for col, key, label in [(GREEN,"stream_GBs","Two-array stream"), (BLUE,"useful_GBs","Baseline stencil")]:
        for batch, style in zip(BATCHES, ("-","--")):
            y = [values[batch,3072,1,t,"baseline"][key] for t in (1,2,4,8)]
            d.plot(range(4), y, style, marker="o" if style=="-" else "s", ms=5, lw=2, color=col,
                   label=label if style=="-" else None)
    d.set_xticks(range(4), ["1 thread","2","4","8"])
    d.set_ylabel("Useful GB/s  ·  16 B per update")
    d.set_ylim(bottom=0)
    for ax in [a,b,c,d]:
        ax.legend(loc="lower left", bbox_to_anchor=(0,1.0), ncol=3, fontsize=8.6,
                  frameon=False, columnspacing=1, borderaxespad=0, handlelength=1.4)
    fig.text(.03, .024, "F / solid = forward, R / dashed = reverse. Timing and profiling use separate runs. Panel D shows modeled traffic at 16 bytes per point.", fontsize=9.6)
    fig.savefig(out, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
