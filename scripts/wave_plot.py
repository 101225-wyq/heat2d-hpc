"""Display raw solve times and paired savings for each of the six timed batches."""
import argparse
import csv
from math import isfinite
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter

from selection_plot import GRID, INK
from selection_run import TIME
from wave_run import FOCUS, JOBS, MODES, batches

STYLE = {"lite": ("V3.1", "#2263a0", "o"),
         "damped": ("Damped shift", "#c55219", "s"),
         "wave": ("Paired sweep", "#087466", "^"),
         "blend": ("Sweep + damping", "#7953a2", "D")}
BATCHES = [name for name, _ in batches() if name.startswith("time")]


def load(directory):
    times = {}
    for name, jobs in batches():
        if name not in BATCHES:
            continue
        with (directory/"paired"/name/"timings.csv").open(newline="") as f:
            reader = csv.reader(f)
            if next(reader, []) != TIME:
                raise ValueError(f"{name} has an unexpected header")
            for phase, batch, *case in jobs:
                values = {mode: [] for mode in MODES}
                for rep in range(1, 9):
                    order = (2, 3, 1, 0) if batch == "B" else (0, 1, 3, 2)
                    for pos, slot in enumerate(order, 1):
                        mode = MODES[(slot+rep+(batch == "B")) % 4]
                        row = next(reader, [])
                        key = [phase, batch, *case, rep, pos, mode]
                        if len(row) != len(TIME) or row[:-3] != list(map(str, key)):
                            raise ValueError(f"missing or misordered trial in {name} for {key}")
                        elapsed, current, previous = map(float, row[-3:])
                        if not (isfinite(elapsed) and elapsed > 0 and 0 <= current <= 1e-12
                                and 0 <= previous <= 1e-12):
                            raise ValueError(f"invalid solve in {name} for {key}")
                        values[mode].append(elapsed)
                times[name, tuple(case)] = values
            if next(reader, None) is not None:
                raise ValueError(f"extra records in {name}")
    return times


def paired_saving(values, mode):
    return median(1-t/base for t, base in zip(values[mode], values["lite"], strict=True))


def plot(directory, out):
    times = load(directory)
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "xtick.color": INK,
                         "ytick.color": INK, "font.size": 10})
    fig = plt.figure(figsize=(16, 10.5))
    fig.text(.035, .945, "Heat2D    /    Large working sets and short solves",
             fontsize=21, weight="bold")
    fig.text(.035, .898, "Elapsed time by round", fontsize=14, weight="bold")
    fig.text(.035, .867, "2048² interior points, 96 steps, 4 MPI ranks × 2 threads.    "
             "Each batch shows eight rounds in order, including scheduling time.", fontsize=11)

    ax = fig.add_axes((.084, .568, .88, .265))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6)
    ax.set_axisbelow(True)
    ax.set_ylabel("Solve time (ms)", labelpad=10)
    ax.grid(axis="y", color=GRID, linewidth=.8)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.set_xlim(-.65, 9*len(BATCHES)-1.35)
    ax.margins(y=.10)
    ax.set_xticks([9*i+3.5 for i in range(len(BATCHES))], [b[4:] for b in BATCHES],
                  weight="bold")
    for i, name in enumerate(BATCHES):
        if i % 2:
            ax.axvspan(9*i-1, 9*i+8, color="#f1f5f9", zorder=-2)
        for mode in MODES:
            title, color, marker = STYLE[mode]
            values = times[name, FOCUS][mode]
            ax.plot(range(9*i, 9*i+8), [1000*t for t in values], marker=marker, color=color,
                    label=title if not i else None, linewidth=1.35, markersize=5,
                    markeredgecolor="white", markeredgewidth=.45)
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.19), ncol=4, frameon=False,
              labelcolor=INK, borderaxespad=0, fontsize=10.5)

    fig.text(.035, .481, "Time saved relative to V3.1", fontsize=14, weight="bold")
    fig.text(.035, .449, "Each dot is the median of eight paired savings in one batch.    "
             "Positive values favor the candidate.    Faster counts batches above zero.",
             fontsize=11)
    top, bottom = .366, .125
    for x, label in ((.035, "Interior"), (.122, "Steps"), (.16, "P × T")):
        fig.text(x, top+.018, label, weight="bold")
    for i, (nx, ny, steps, ranks, team) in enumerate(JOBS):
        y = top-(i+.5)*(top-bottom)/len(JOBS)
        size = f"{nx}²" if nx == ny else f"{nx} × {ny}"
        for x, label in ((.035, size), (.122, str(steps)), (.16, f"{ranks} × {team}")):
            fig.text(x, y, label, va="center", fontsize=10.5)

    # All three panels use the same scale and include the entire measured range.
    savings = {(job, mode): [paired_saving(times[b, job], mode) for b in BATCHES]
               for job in JOBS for mode in MODES[1:]}
    lo = min(-.05, min(map(min, savings.values())))
    hi = max(.05, max(map(max, savings.values())))
    pad = .07*(hi-lo)
    for x, mode in zip((.208, .47, .732), MODES[1:]):
        label, color, _ = STYLE[mode]
        width = .197
        ax = fig.add_axes((x, bottom, width, top-bottom))
        ax.set_xlim(lo-pad, hi+pad)
        ax.set_ylim(len(JOBS)-.5, -.5)
        ax.spines[:].set_visible(False)
        ax.set_yticks([])
        ax.tick_params(length=0, pad=6)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, linewidth=.8)
        ax.axvline(0, color=INK, linestyle="--", linewidth=1)
        fig.text(x, top+.018, label, color=color, weight="bold", fontsize=12)
        fig.text(x+width+.027, top+.018, "Faster", weight="bold", ha="center")
        for i, job in enumerate(JOBS):
            if i % 2:
                ax.axhspan(i-.49, i+.49, color="#f1f5f9", zorder=-2)
            values = savings[job, mode]
            for k, value in enumerate(values):
                y = i + .135*(k-(len(BATCHES)-1)/2)
                ax.hlines(y, 0, value, color=color, alpha=.42, linewidth=1.2)
                ax.scatter(value, y, color=color, s=22, zorder=3)
            count = sum(v > 0 for v in values)
            ax.text(1+.027/width, i, f"{count}/{len(BATCHES)}",
                    transform=ax.get_yaxis_transform(), ha="center", va="center",
                    weight="bold", color=color, fontsize=11)

    fig.text(.035, .057, "Paired saving = 1 − candidate time / V3.1 time within the same round.    "
             "Dots in each row run from 1A to 3B, top to bottom.    P × T = ranks × threads per rank.",
             color="#455d72", fontsize=10)
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
