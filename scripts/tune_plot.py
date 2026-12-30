"""Show the cost of both adaptive selectors on the same grid and refinement."""
import argparse
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from direction_report import read
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from selector_plot import FIXED


def load(path):
    groups = {}
    for row in read(path):
        key = int(row["nx"]), row["layout"], int(row["rx"]), int(row["ry"])
        methods = groups.setdefault(key, {})
        name = row["method"]
        if name in methods or not 0 < float(row["total_ms"]) <= float(row["p90_ms"]) < float("inf"):
            raise ValueError(f"duplicate method or invalid timing for {key} {name}")
        methods[name] = row
    if not groups:
        raise ValueError("empty tuning summary")
    for key, methods in groups.items():
        if methods.keys() != set(FIXED) | {"none", "adaptive-v1", "adaptive"}:
            raise ValueError(f"incomplete tuning summary for {key}")
        old, new = methods["adaptive-v1"], methods["adaptive"]
        split = new["split"]
        if split not in ("prior", "holdout") or any(r["split"] != split for r in methods.values()):
            raise ValueError(f"inconsistent split for {key}")
        for row in (old, new):
            chosen = row["chosen"]
            if (chosen not in FIXED or int(row["iterations"]) != int(methods[chosen]["iterations"])
                    or not 0 < float(row["selection_us"]) < 1000*float(row["total_ms"])):
                raise ValueError(f"inconsistent selector result for {key}")
        gain = 100*(1-float(new["total_ms"])/float(old["total_ms"]))
        if not isfinite(gain):
            raise ValueError(f"invalid time ratio for {key}")
        yield old, new, gain


def plot(data, out):
    rows = list(load(data))
    groups = {s: [r for r in rows if r[0]["split"] == s] for s in ("prior", "holdout")}
    length = len(rows) + sum(bool(g) for g in groups.values())
    height = 2.15 + .36*length
    fig = plt.figure(figsize=(14.4, height))
    ax = fig.add_axes([.035, .85/height, .93, (height-1.74)/height])
    ax.set_xlim(0, 100)
    ax.set_ylim(length-.5, -1.5)
    ax.set_axis_off()

    def label(x, y, text, color=INK, align="left", bold=False, size=10.3):
        ax.text(x, y, text, color=color, va="center", ha=align,
                weight="bold" if bold else "normal", fontsize=size)

    fig.text(.035, 1-.38/height, "Heat2D   /   Adaptive PCG before and after tuning",
             color=INK, fontsize=18, weight="bold")
    fig.text(.035, 1-.69/height, "Serial PCG    ·    Each pair shows V1 → tuned.    "
             "Selection and total times are medians. Total time includes selection.",
             color=MUTED, fontsize=10.5)
    for x, title in ((0, "n"), (4, "Layout"), (15, "Ratio"), (21, "Selected method"),
                     (40.5, "Iterations"), (52.5, "Selection (µs)"), (65.5, "Total (ms)"),
                     (81, "Time saved vs V1")):
        label(x, -1, title, bold=True, size=10)
    lo = min(-1., min(r[2] for r in rows))
    hi = max(1., max(r[2] for r in rows))
    scale = 12/(hi-lo)
    zero = 81-lo*scale
    y = 0
    for split, items in groups.items():
        if not items:
            continue
        ax.axhspan(y-.5, y+.5, color="#eef4fa", lw=0)
        title = "Prior cases" if split == "prior" else "Held-out cases"
        changed = sum(a["chosen"] != b["chosen"] for a, b, _ in items)
        first, last = (sum(float(r[i]["total_ms"]) for r in items) for i in (0, 1))
        label(.5, y, f"{title}     /     {changed} of {len(items)} choices changed"
              f"     /     Sum of medians     {first:,.2f} → {last:,.2f} ms", BLUE, bold=True)
        y += 1
        ax.vlines(zero, y-.5, y+len(items)-.5, color=MUTED, lw=.8)
        for old, new, gain in items:
            label(0, y, new["nx"])
            label(4, y, new["layout"])
            ratio = new["rx"]+"×" if new["rx"] == new["ry"] else new["rx"]+"/"+new["ry"]
            label(19.5, y, ratio, INK, "right", int(new["rx"]) == 4)
            label(21, y, old["chosen"], MUTED)
            label(29.5, y, "→", MUTED, "center")
            label(31, y, new["chosen"], bold=old["chosen"] != new["chosen"])
            for x, end, key, fmt in ((45, 51, "iterations", ",d"), (57.5, 64, "selection_us", ".2f"),
                                     (71.5, 79, "total_ms", ".2f")):
                cast = int if key == "iterations" else float
                label(x, y, format(cast(old[key]), fmt), MUTED, "right")
                label(x+1.35, y, "→", MUTED, "center")
                label(end, y, format(cast(new[key]), fmt), INK, "right")
            color = TEAL if gain > 0 else RUST if gain < 0 else MUTED
            ax.barh(y, scale*gain, left=zero, color=color, height=.32)
            text = f"{gain:+.1f}%" if abs(gain) >= .05 else "≈0.0%"
            label(100, y, text, color, "right", bold=True)
            ax.axhline(y+.5, color=GRID, lw=.6)
            y += 1
    fig.text(.035, .47/height, "n counts intervals per axis. Ratios show x/y when compression differs by axis. "
             "Bold method names mark changes in selection.", color=MUTED, fontsize=10)
    fig.text(.035, .22/height, "Time saved = 1 − tuned median / V1 median. Positive values mean faster solves. "
             "Small differences can reflect timing noise.", color=MUTED, fontsize=10)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=132, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
