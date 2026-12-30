"""Compare the adaptive PCG solve with the fastest fixed candidate per grid."""
import argparse
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from direction_report import read
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL

FIXED = ("block-auto", "block-var", "line-xyx", "line-yxy")


def load(path):
    groups = {}
    for row in read(path):
        key = int(row["nx"]), row["layout"]
        methods = groups.setdefault(key, {})
        name, time = row["method"], float(row["total_ms"])
        if name in methods or not isfinite(time) or time <= 0:
            raise ValueError(f"duplicate method or invalid time for {key} {name}")
        methods[name] = row
    if not groups:
        raise ValueError("empty selector summary")
    for key, methods in groups.items():
        if methods.keys() != set(FIXED) | {"adaptive", "none"}:
            raise ValueError(f"incomplete selector summary for {key}")
        row = methods["adaptive"]
        chosen = row["chosen"]
        total, p90, cost = (float(row[k]) for k in ("total_ms", "p90_ms", "selection_us"))
        if (chosen not in FIXED or row["split"] not in ("prior", "holdout") or
                not total <= p90 < float("inf") or not 0 < cost < 1000*total or
                int(row["iterations"]) != int(methods[chosen]["iterations"])):
            raise ValueError(f"inconsistent selector result for {key}")
        times = {name: float(methods[name]["total_ms"]) for name in FIXED}
        fastest = min(times, key=times.get)
        if times[chosen] == times[fastest]:
            fastest = chosen
        yield row, fastest, 100*(total/times[fastest]-1)


def plot(data, out):
    rows = list(load(data))
    groups = {s: [r for r in rows if r[0]["split"] == s] for s in ("prior", "holdout")}
    length = len(rows) + sum(bool(g) for g in groups.values())
    height = 2.15 + .39*length
    fig = plt.figure(figsize=(13.8, height))
    ax = fig.add_axes([.035, .85/height, .93, (height-1.74)/height])
    ax.set_xlim(0, 100)
    ax.set_ylim(length-.5, -1.5)
    ax.set_axis_off()

    def label(x, y, text, color=INK, align="left", bold=False, size=10.5):
        ax.text(x, y, text, color=color, va="center", ha=align,
                weight="bold" if bold else "normal", fontsize=size)

    fig.text(.035, 1-.38/height, "Heat2D   /   Adaptive preconditioner selection",
             color=INK, fontsize=18, weight="bold")
    fig.text(.035, 1-.69/height, "Serial PCG    ·    Runs are the longest chains of strong connections.    "
             "Selection and total times are medians. Total time includes selection.",
             color=MUTED, fontsize=10.5)
    for x, text in ((0, "Grid  /  layout"), (15, "Runs x / y"), (25, "Chosen"),
                    (36, "Best fixed"), (79, "Time gap vs best fixed")):
        label(x, -1, text, bold=True, size=10)
    for x, text in ((51, "Iters"), (60, "Pick (µs)"), (69, "Total (ms)"), (77, "P90 (ms)")):
        label(x, -1, text, align="right", bold=True, size=10)

    gaps = [gap for _, _, gap in rows]
    lo, hi = min(-1., min(gaps)), max(1., max(gaps))
    scale = 14/(hi-lo)
    zero = 79-lo*scale
    y = 0
    for split, items in groups.items():
        if not items:
            continue
        ax.axhspan(y-.5, y+.5, color="#eef4fa", lw=0)
        title = "Prior layouts" if split == "prior" else "Held-out layouts"
        hits = sum(r["chosen"] == best for r, best, _ in items)
        label(.5, y, f"{title}     /     {hits} of {len(items)} picks match the fastest fixed candidate", BLUE, bold=True)
        y += 1
        ax.vlines(zero, y-.5, y+len(items)-.5, color=MUTED, lw=.8)
        for r, best, gap in items:
            match = r["chosen"] == best
            color = TEAL if match else RUST
            label(0, y, f'{r["nx"]}   {r["layout"]}')
            label(18.5, y, f'{r["run_x"]} / {r["run_y"]}', MUTED, "center")
            label(25, y, r["chosen"], color, bold=True)
            label(36, y, best)
            label(51, y, f'{int(r["iterations"]):,}', align="right")
            for x, k in ((60, "selection_us"), (69, "total_ms"), (77, "p90_ms")):
                label(x, y, f'{float(r[k]):.2f}', MUTED if x == 77 else INK, "right")
            ax.barh(y, scale*gap, left=zero, color=color, height=.32)
            gap_text = f"{gap:+.2f}%" if abs(gap) < .05 else f"{gap:+.1f}%"
            label(100, y, gap_text, color, "right", bold=True)
            ax.axhline(y+.5, color=GRID, lw=.6)
            y += 1
    fig.text(.035, .47/height, "Best fixed is the lowest median among block-auto, block-var, line-xyx and line-yxy. "
             "Grid size counts intervals per axis.", color=MUTED, fontsize=10)
    fig.text(.035, .22/height, "Gap = adaptive median / best fixed median − 1. Positive means slower. "
             "Separate timing samples allow a negative gap even for matching picks.", color=MUTED, fontsize=10)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=132, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
