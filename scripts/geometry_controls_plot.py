"""Show measured XYX iteration savings by chain start, length and compression."""
import argparse
from math import isclose, log
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle

from direction_report import read
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from geometry_fit import KNOTS
from geometry_probe import design

BREAK_EVEN = 100*(1-273/289)
TARGETS = {(28, 16, 8, 7, 18, 3), (32, 24, 16, 8, 8, 4)}


def load(path):
    savings = {}
    for row in read(path):
        key = tuple(int(row[k]) for k in ("n", "rx", "ry", "sx", "sy", "length"))
        n, _, _, sx, sy, _ = key
        fit = int(abs(sx-n//4)+abs(sy-n//4) == 1)
        x, y = int(row["xyx"]), int(row["yxy"])
        if key in savings or min(x, y) <= 0 or int(row["fit"]) != fit:
            raise ValueError(f"invalid control for {key}")
        gain = 100*(1-x/y)
        if not (isclose(float(row["saved_pct"]), gain, abs_tol=1e-10)
                and isclose(float(row["log_gain"]), log(y/x), abs_tol=1e-12)):
            raise ValueError(f"iteration mismatch for {key}")
        savings[key] = gain
    expected = [(n, rx, ry, *map(int, name.split("-")[1:])) for n, name, rx, ry in design()]
    if set(expected) != savings.keys():
        raise ValueError("unexpected or incomplete control matrix")
    return {key: savings[key] for key in expected}


def plot(data, out):
    values = load(data)
    limits = min(0, min(values.values())), max(12, max(values.values()))
    norm = TwoSlopeNorm(vmin=limits[0], vcenter=BREAK_EVEN, vmax=limits[1])
    colors = LinearSegmentedColormap.from_list("savings", [RUST, "#fff5e8", TEAL])
    fig, axes = plt.subplots(3, 3, figsize=(17, 9.4))
    fig.subplots_adjust(left=.085, right=.978, top=.789, bottom=.127, wspace=.068, hspace=.21)
    fig.text(.028, .944, "Heat2D   /   How chain position and length change PCG iterations",
             color=INK, fontsize=18, weight="bold")
    fig.text(.028, .896, f"{len(values)} XYX and YXY pairs    ·    32 steps per solve    ·    "
             "Savings = 100 × (1 − XYX iterations / YXY iterations)", color=MUTED, fontsize=11)
    fig.text(.028, .855, f"XYX must save more than {BREAK_EVEN:.2f}% of iterations to offset its "
             "estimated cost per iteration.", color=MUTED, fontsize=10.5)

    scale = fig.add_axes([.687, .918, .29, .024])
    ticks = [limits[0], 3, BREAK_EVEN, 9, limits[1]]
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=colors), cax=scale,
                       orientation="horizontal", ticks=ticks)
    bar.set_ticklabels([f"{v:.2f}%" if v == BREAK_EVEN else f"{v:g}%" for v in ticks])
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9, colors=MUTED, length=3)
    scale.axvline(BREAK_EVEN, lw=1, color=INK)
    fig.text(.687, .855, "Below break-even", color=RUST, fontsize=10, weight="bold")
    fig.text(.977, .855, "Above break-even", color=TEAL, fontsize=10, weight="bold", ha="right")

    for i, n in enumerate((28, 32, 36)):
        for j, (rx, ry) in enumerate(KNOTS):
            ax = axes[i, j]
            starts = [(sx, sy) for size, x, y, sx, sy, k in values if (size, x, y, k) == (n, rx, ry, 3)]
            ax.set_xlim(0, len(starts))
            ax.set_ylim(3.65, 0)
            ax.set_axis_off()
            if i == 0:
                ax.set_title(f"Compression     X ×{rx}    /    Y ×{ry}", color=INK, fontsize=11.5,
                             fontweight="bold", pad=9)
            if j == 0:
                for h, label in ((.33, f"n = {n}"), (1.18, "3 gaps"), (2.18, "4 gaps"), (3.12, "Δ  (pp)")):
                    ax.text(-.25, h, label, color=INK if h < 3 else MUTED, fontsize=11,
                            weight="bold" if h < 1 else "normal", ha="right", va="center")
            for col, (sx, sy) in enumerate(starts):
                fitted = abs(sx-n//4)+abs(sy-n//4) == 1
                ax.text(col+.5, .33, f"{sx}/{sy}", color=BLUE if fitted else MUTED,
                        fontsize=9.1, ha="center", va="center", weight="bold" if fitted else "normal")
                for length in (3, 4):
                    key = n, rx, ry, sx, sy, length
                    gain = values[key]
                    color = colors(norm(gain))
                    light = sum(w*((c+.055)/1.055)**2.4 for w, c in zip((.2126, .7152, .0722), color))
                    top = length-2.32
                    ax.add_patch(Rectangle((col, top), 1, 1, facecolor=color,
                                           edgecolor="white", linewidth=1))
                    if key in TARGETS:
                        ax.add_patch(Rectangle((col+.03, top+.03), .94, .94, fill=False,
                                               edgecolor=INK, linewidth=2.1))
                    ax.text(col+.5, top+.5, f"{gain:.2f}", ha="center", va="center", fontsize=9.1,
                            color="white" if light < .18 else "#071421")
                delta = values[n, rx, ry, sx, sy, 4]-values[n, rx, ry, sx, sy, 3]
                ax.text(col+.5, 3.12, f"{delta:+.1f}" if abs(delta) >= .05 else "0.0",
                        ha="center", va="center", fontsize=9.4, color=MUTED)
            ax.axhline(3.6, color=GRID, lw=.75)
    fig.text(.028, .074, "n counts intervals per axis. Column labels give zero-based X/Y gap starts. "
             "Blue labels mark calibration starts. Dark outlines mark the two prior cases.",
             color=MUTED, fontsize=10.5)
    fig.text(.028, .035, "Each colored cell is a measured iteration saving (%). "
             "Δ is the four-gap saving minus the three-gap saving in percentage points. "
             "The break-even line uses the local cost model.", color=MUTED, fontsize=10.5)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=132, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
