"""Compare iteration counts and end-to-end wall times at 64-fold refinement on both axes."""
import argparse
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from direction_report import DUAL_METHODS, read
from front_plot import BLUE, GRID, INK, MUTED, TEAL


def load(path):
    grids = {24: {}, 48: {}}
    rounds = set()
    for r in read(path):
        n = int(r["nx"])
        if n not in grids or (int(r["ny"]), int(r["rx"]), int(r["ry"])) != (n, 64, 64):
            continue
        m = r["method"]
        if m not in DUAL_METHODS or m in grids[n]:
            raise ValueError(f"unknown or duplicate method for n={n}: {m}")
        steps, count = int(r["steps"]), int(r["iterations"])
        median, p90 = float(r["total_ms"]), float(r["p90_ms"])
        if steps != 32 or count < steps or not (0 < median <= p90 and isfinite(p90)):
            raise ValueError(f"invalid count or timing for n={n}: {m}")
        grids[n][m] = count, median, p90
        rounds.add(int(r["rounds"]))
    if any(set(g) != set(DUAL_METHODS) for g in grids.values()) or len(rounds) != 1:
        raise ValueError("incomplete comparison or unequal sample counts")
    return grids, rounds.pop()


def plot(data, out):
    grids, rounds = load(data)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
                         "xtick.color": MUTED, "ytick.color": INK})
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    fig.subplots_adjust(left=.12, right=.803, bottom=.11, top=.792, hspace=.43, wspace=.38)
    fig.text(.039, .942, "Heat2D   /   Preconditioning with refinement on both axes",
             fontsize=20, weight="bold")
    fig.text(.04, .891, f"First interval compressed 64× in x and y     ·     32 backward Euler steps"
             f"     ·     {rounds} timed solves per method     ·     Serial CPU", fontsize=12, color=MUTED)

    for (n, group), (left, right) in zip(grids.items(), axes):
        counts, medians, tails = zip(*(group[m] for m in DUAL_METHODS))
        rows = range(len(DUAL_METHODS))
        for ax, peak in ((left, max(counts)), (right, max(tails))):
            ax.spines[:].set_visible(False)
            ax.set_yticks(rows, DUAL_METHODS if ax is left else [])
            ax.set_ylim(len(rows)-.5, -.5)
            ax.set_xlim(0, 1.04*peak)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
            ax.set_axisbelow(True)
            ax.grid(axis="x", color=GRID, lw=.8)
            ax.tick_params(length=0, pad=7)
            ax.tick_params(axis="x", labelsize=10)
            ax.axhline(3.5, color=GRID, lw=.9)
        left.set_title(f"{n} × {n} intervals   /   Total iterations", loc="left", pad=12,
                       fontsize=13, weight="bold")
        right.set_title("Total wall time (ms)", loc="left", pad=12, fontsize=13, weight="bold")
        for x, title in ((1.27, "Median"), (1.52, "P90")):
            right.text(x, 1.055, title, transform=right.transAxes, ha="right", weight="bold")
        for i, m in enumerate(DUAL_METHODS):
            color = TEAL if m == "block-xy" else BLUE if m.startswith("line-") else "#8095a8"
            left.barh(i, counts[i], height=.51, color=color)
            right.barh(i, medians[i], height=.51, color=color)
            right.hlines(i, medians[i], tails[i], color=INK, lw=1.4)
            right.plot(tails[i], i, marker="|", color=INK, ms=10, mew=1.8)
            for ax, x, value, best in ((left, 1.18, f"{counts[i]:,}", counts[i] == min(counts)),
                                       (right, 1.27, f"{medians[i]:,.2f}", medians[i] == min(medians)),
                                       (right, 1.52, f"{tails[i]:,.2f}", tails[i] == min(tails))):
                ax.text(x, i, value, transform=ax.get_yaxis_transform(), ha="right", va="center",
                        weight="bold" if best else "normal")
    fig.text(.04, .029, "Time bars show medians. Vertical marks show P90. Bold values are column minima"
             " for each grid. Axis scales vary by grid.", fontsize=10.5, color=MUTED)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
