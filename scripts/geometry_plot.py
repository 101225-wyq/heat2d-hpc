"""Compare the fixed and geometry-aware models with the measured sweep costs."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cost_plot import SWEEPS, load
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL

OLD, NEW = "sweep-cost", "sweep-geometry"


def plot(data, out):
    rows = list(load(data, OLD, NEW))
    groups = {s: [r for r in rows if r[0]["split"] == s] for s in ("prior", "holdout")}
    length = len(rows) + sum(bool(g) for g in groups.values())
    height = 2.95 + .37*length
    fig = plt.figure(figsize=(17, height))
    ax = fig.add_axes([.031, 1.28/height, .938, (height-2.2)/height])
    ax.set_xlim(0, 100)
    ax.set_ylim(length-.5, -2)
    ax.set_axis_off()

    def label(x, y, text, color=INK, align="center", bold=False, size=10.2):
        ax.text(x, y, text, color=color, va="center", ha=align,
                weight="bold" if bold else "normal", fontsize=size)

    fig.text(.031, 1-.4/height, "Heat2D   /   Does strong-chain geometry improve the first sweep?",
             color=INK, fontsize=18, weight="bold")
    fig.text(.031, 1-.72/height, f"Serial PCG    ·    {OLD} → {NEW}    ·    32 steps per solve    ·    "
             "X means XYX and Y means YXY. Both total times include selection.",
             color=MUTED, fontsize=10.5)
    zero = 84.7
    for x, title, note in ((4.4, "Grid", "n  /  layout"), (11.7, "Factors", "x / y"),
                           (17.1, "First", "old → new"), (27.5, "XYX / YXY cost", ""),
                           (40, "Iterations", "old → new"), (50.6, "Selection (µs)", "old → new"),
                           (62.1, "Total (ms)", "old → new"), (71.9, "Wins", "paired"),
                           (88, "Time saved vs sweep-cost", "")):
        label(x, -1.48, title, bold=True)
        if note:
            label(x, -.9, note, MUTED, size=9.2)
    for x, note in ((22.5, "old"), (27.5, "new"), (32.5, "actual"), (zero, "slower    |    faster")):
        label(x, -.9, note, MUTED, size=9.2)
    scale = 8.5/max(1., max(abs(r[-1]) for r in rows))
    y = 0
    for split, items in groups.items():
        if not items:
            continue
        ax.axhspan(y-.5, y+.5, color="#eef4fa", lw=0)
        title = "Prior cases" if split == "prior" else "Held-out cases"
        changed = sum(r[0]["chosen"] != r[1]["chosen"] for r in items)
        first, last = (sum(float(r[i]["total_ms"]) for r in items) for i in (0, 1))
        label(.45, y, f"{title}     /     First axis changed in {changed} of {len(items)}"
              f"     /     Sum of median times     {first:,.2f} → {last:,.2f} ms", BLUE, "left", bold=True)
        y += 1
        ax.vlines(zero, y-.5, y+len(items)-.5, color=MUTED, lw=.8)
        for old, new, predicted, observed, gain in items:
            prior = float(old["predicted_cost_ratio"])
            if not 0 < prior < float("inf"):
                raise ValueError("invalid baseline forecast")
            label(0, y, new["nx"], align="left")
            label(2, y, new["layout"], align="left")
            label(11.7, y, f'{new["rx"]}/{new["ry"]}')
            before, after = (SWEEPS[r["chosen"]] for r in (old, new))
            label(17.1, y, f"{before} → {after}", BLUE if before != after else MUTED, bold=before != after)
            label(22.5, y, f"{prior:.3f}", MUTED)
            label(27.5, y, f"{predicted:.3f}")
            label(32.5, y, f"{observed:.3f}")
            for x, end, key, fmt in ((38.9, 44.1, "iterations", ",d"), (49.4, 55.6, "selection_us", ".2f"),
                                     (60.9, 67.9, "total_ms", ".2f")):
                cast = int if key == "iterations" else float
                label(x, y, format(cast(old[key]), fmt), MUTED, "right")
                label(x+1.2, y, "→", MUTED)
                label(end, y, format(cast(new[key]), fmt), INK, "right")
            label(71.9, y, f'{new["wins"]}/{new["rounds"]}')
            color = TEAL if gain > 0 else RUST if gain < 0 else MUTED
            ax.barh(y, scale*gain, left=zero, color=color, height=.33)
            text = f"{gain:+.1f}%" if abs(gain) >= .05 else "≈0.0%"
            label(100, y, text, color, "right", bold=True)
            ax.axhline(y+.5, color=GRID, lw=.6)
            y += 1
    notes = ("n counts intervals per axis. Factors are compression ratios. In run-7-18-3, the X and Y "
             "chains start at zero-based gap indices 7 and 18 and each spans 3 gaps.",
             "The first two ratios predict XYX / YXY. The third uses measured fixed-sweep medians "
             "excluding setup. Values above 1 favor Y.",
             "Selection and total times are medians. Wins count rounds with a lower total for sweep-geometry. "
             "Time saved = 1 − new median / old median. Small differences can reflect noise.")
    for i, note in enumerate(notes):
        fig.text(.031, (.88-.30*i)/height, note, color=MUTED, fontsize=10)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=132, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
