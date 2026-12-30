"""Plot matched schedule timings and per-thread observations from the replay CSVs."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, GRID, A, B, TEAL = "#132f48", "#dce5ed", "#2263a0", "#cc5b23", "#007967"
BATCHES = ("A", "B")
COLORS = (A, B)
MODES = ("baseline", "local", "linear", "split", "overlap", "alternating", "weighted", "combined")
PAIRS = (("baseline", "local"), ("local", "linear"), ("linear", "split"),
         ("split", "overlap"), ("overlap", "alternating"),
         ("overlap", "weighted"), ("overlap", "combined"))
SIZES = (256, 1024, 2048, 3072)


def load(path):
    """Use the square 4x2 cases only. Recheck all displayed timing ratios."""
    def records(name):
        with (path / name).open(newline="") as f:
            for row in csv.DictReader(f):
                if (row["ranks"], row["threads"]) == ("4", "2") and row["nx"] == row["ny"]:
                    yield row

    def unique(rows, key):
        data = {}
        for row in rows:
            k = key(row)
            if k in data:
                raise ValueError(f"duplicate entry {k}")
            data[k] = row
        return data

    summary = unique(records("summary.csv"), lambda r: (r["batch"], int(r["nx"]), r["mode"]))
    if set(summary) != {(b, n, m) for b in BATCHES for n in SIZES for m in MODES}:
        raise ValueError("expected both batches, four sizes and eight schedules")
    for r in summary.values():
        if not 0 <= float(r["max_diff"]) <= 1e-12 or not isfinite(float(r["end_gap_us"])):
            raise ValueError("invalid profile or numerical mismatch")

    def focus(name):
        return (r for r in records(name) if r["nx"] == "1024" and r["steps"] == "192")

    effects = unique(focus("effects.csv"), lambda r: (r["batch"], r["control"], r["candidate"]))
    # All ranks record the same MPI_MAX reduction for a given run.
    raw = unique((r for r in focus("timings.csv") if r["rank"] == "0"),
                 lambda r: (r["batch"], r["mode"], int(r["repeat"])))
    paired = {}
    for batch in BATCHES:
        for control, candidate in PAIRS:
            ratios = [float(raw[batch, control, k]["max_s"])/float(raw[batch, candidate, k]["max_s"])
                      for k in range(1, 9)]
            key = batch, control, candidate
            if (not all(0 < x < float("inf") for x in ratios) or
                    not isclose(median(ratios), float(effects[key]["paired_ratio"]), rel_tol=1e-8)):
                raise ValueError(f"inconsistent timing ratio for {key}")
            paired[key] = ratios
    return summary, paired


def plot(path, out):
    summary, paired = load(path)
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "ytick.color": INK,
                         "xtick.color": INK, "font.size": 10})
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(14, 9.5))
    fig.subplots_adjust(left=.151, right=.947, top=.797, bottom=.114, wspace=.44, hspace=.49)
    fig.text(.035, .94, "Heat2D    /    Row assignment and thread balance", weight="bold", fontsize=21)
    fig.text(.035, .898, "4 MPI ranks × 2 OpenMP threads     •     1024² interior points and 192 steps in A–C     •     Two batches on eight pinned cores", fontsize=11)
    for x, (batch, clr, marker) in zip([.036, .132], zip(BATCHES, COLORS, ["●", "■"])):
        fig.text(x, .857, marker + "  Batch " + batch, color=clr, weight="bold")
    fig.text(.234, .857, "A–B   Control time / candidate time. Values above 1 favor the candidate.", color="#455d72")
    for ax, title, axis in [(a, "A    Paired median speedup", "x"),
                            (b, "B    Overlap / weighted by repeat", "y"),
                            (c, "C    Step-end wait gap", "x"),
                            (d, "D    Generic cache misses by grid size", "y")]:
        ax.set_title(title, loc="left", fontsize=13, weight="bold", pad=13)
        ax.spines[:].set_visible(False)
        ax.grid(axis=axis, color=GRID, linewidth=.8)
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
    a.axvline(1, color=INK, ls="--", lw=1)
    a.axhspan(4.52, 5.48, color="#eef3f7", zorder=-2)
    a.set_yticks(range(len(PAIRS)), [f"{i} / {j}" for i, j in PAIRS])
    a.set_ylim(6.55, -.55)
    c.axvline(0, color=INK, ls="--", lw=1)
    c.set_yticks(range(8), MODES)
    c.set_ylim(7.55, -.55)
    c.set_xlabel("Worker − MPI primary  (µs / step)", labelpad=9)
    b.axhline(1, color=INK, ls="--", lw=1)
    b.set_xticks(range(1, 9))
    b.set_xlabel("Paired repeat", labelpad=9)
    for batch, color, marker, shift in zip(BATCHES, COLORS, ["o", "s"], [-.14, .14]):
        med = [median(paired[batch, i, j]) for i, j in PAIRS]
        a.scatter(med, [y+shift for y in range(len(PAIRS))], c=color, marker=marker, s=44, zorder=3)
        ratios = paired[batch, "overlap", "weighted"]
        b.scatter([i+shift*.55 for i in range(1, 9)], ratios, color=color, marker=marker, s=44, zorder=3)
        b.axhline(median(ratios), color=color, lw=1.4)
        b.text(1.015, median(ratios), f"{median(ratios):.3f}", transform=b.get_yaxis_transform(),
               color=color, va="center", fontsize=9, weight="bold")
        gap = [float(summary[batch,1024,m]["end_gap_us"]) for m in MODES]
        c.barh([i+shift for i in range(8)], gap, height=.26, color=color)
    a.set_xlabel("Median of 8 same-repeat ratios", labelpad=9)
    b.set_ylabel("Speedup  ·  lines mark medians")
    if all(r["miss_per_k"] for r in summary.values()):
        for mode, color, shift in [("overlap", INK, -.18), ("alternating", TEAL, 0),
                                   ("combined", "#9764a6", .18)]:
            for k,n in enumerate(SIZES):
                vals = [float(summary[batch,n,mode]["miss_per_k"]) for batch in BATCHES]
                if not all(0 <= v < float("inf") for v in vals):
                    raise ValueError("invalid cache count")
                d.plot([k+shift]*2, vals, color=color, lw=1.4)
                for idx, symbol in enumerate(("o", "s")):
                    d.scatter(k+shift, vals[idx], marker=symbol, s=40, edgecolor=color, lw=1.6,
                              facecolor=color if not idx else "white", zorder=3,
                              label=mode if not (idx or k) else None)
        d.text(.98, .93, "●  A     □  B", ha="right", va="top", transform=d.transAxes,
               color=INK, fontsize=9, bbox=dict(facecolor="white", edgecolor="none", pad=2))
        d.set_ylabel("Misses per 1,000 updates")
        d.set_xticks(range(4), [f"{n}²" for n in SIZES])
        d.set_xlim(-.45, 3.45)
        d.legend(loc="upper center", bbox_to_anchor=(.5,-.09), ncol=3, frameon=False, fontsize=9,
                 columnspacing=1, handletextpad=.2)
    else:
        d.axis("off")
        d.text(.5, .5, "Hardware counters unavailable", transform=d.transAxes, ha="center")
    fig.text(.035, .025, "C–D   Separate profiling runs, 5 repeats. Positive gap means workers wait longer. Generic hardware events do not identify a cache level.", fontsize=10)
    fig.savefig(out, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
