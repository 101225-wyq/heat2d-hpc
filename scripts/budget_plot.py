"""Compare the budgeted scheduler with V2 and fixed combined by batch."""
import argparse
import csv
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter

from selection_plot import BATCHES, GRID, INK

CONTROLS = (("v2_ms", "Time saved vs V2"), ("combined_ms", "Time saved vs fixed combined"))


def load(directory):
    jobs, changes = {}, {}
    with (directory/"summary.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            job = tuple(int(row[k]) for k in ("nx", "ny", "steps", "ranks", "threads"))
            batch = row["batch"]
            if min(job) <= 0 or (job, batch) in changes:
                raise ValueError("invalid or duplicate configuration")
            slab, minimum = int(row["bytes"]), int(row["minimum"])
            if min(slab, minimum) <= 0 or jobs.setdefault(job, (slab, minimum)) != (slab, minimum):
                raise ValueError("invalid or inconsistent budget")
            elapsed = float(row["adaptive_ms"])
            controls = [float(row[key]) for key, _ in CONTROLS]
            if not all(isfinite(t) and t > 0 for t in [elapsed, *controls]):
                raise ValueError("invalid median")
            changes[job, batch] = [100*(1-elapsed/t) for t in controls]
    if not jobs or changes.keys() != {(job, b) for job in jobs for b, *_ in BATCHES}:
        raise ValueError("expected two batches per configuration")
    return jobs, changes


def plot(directory, out):
    jobs, changes = load(directory)
    plt.rcParams.update({"text.color": INK, "xtick.color": INK, "font.size": 10})
    height = 3.1 + .62*len(jobs)
    fig = plt.figure(figsize=(16, height))
    top, bottom = 1-1.63/height, 1.47/height
    fig.text(.03, 1-.48/height, "Heat2D    /    Adaptive scheduling V3", weight="bold", fontsize=21)
    fig.text(.03, 1-.84/height, "Full-solve medians including selection.    "
             "Positive values favor V3.    Negative values indicate a slowdown.", fontsize=11)
    for x, (batch, color, marker, _) in zip((.76, .865), BATCHES):
        fig.text(x, 1-.84/height, ("●" if marker == "o" else "■") + "  Batch " + batch,
                 color=color, weight="bold", fontsize=11)

    header = top+.18/height
    columns = (.03, .119, .164, .211, .26, .302)
    for x, name in zip(columns, ("Interior", "Steps", "P × T", "MiB", "Min", "V3 path")):
        fig.text(x, header, name, weight="bold", fontsize=10.5)
    for i, ((nx, ny, steps, ranks, team), (slab, minimum)) in enumerate(jobs.items()):
        y = top - (i+.5)*(top-bottom)/len(jobs)
        layout = ranks > 1 and team > 1 and ny//ranks >= 4*team
        path = "Combined" if steps < minimum else "Probe"
        size = f"{nx}²" if nx == ny else f"{nx} × {ny}"
        labels = (size, str(steps), f"{ranks} × {team}", f"{slab/2**20:.2f}",
                  str(minimum) if layout else "—", path if layout else "Baseline")
        for x, label in zip(columns, labels):
            fig.text(x, y, label, va="center", fontsize=10.5,
                     color="#087466" if label == "Combined" else INK)

    # Both panels share a zero line and a common range including every measurement.
    values = [v for pair in changes.values() for v in pair]
    lo, hi = min(-5, min(values)), max(5, max(values))
    pad = .06*(hi-lo)
    for k, (x, (_, title)) in enumerate(zip((.388, .704), CONTROLS)):
        width = .217
        ax = fig.add_axes((x, bottom, width, top-bottom))
        ax.set_xlim(lo-pad, hi+pad)
        ax.set_ylim(len(jobs)-.5, -.5)
        ax.set_yticks([])
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
        ax.xaxis.set_major_formatter(PercentFormatter(100, decimals=0))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, linewidth=.8)
        ax.axvline(0, color=INK, linestyle="--", linewidth=1)
        fig.text(x, header, title, fontsize=12, weight="bold")
        for i, job in enumerate(jobs):
            if i % 2:
                ax.axhspan(i-.48, i+.48, color="#f1f5f9", zorder=-2)
            for batch, color, marker, offset in BATCHES:
                change = changes[job, batch][k]
                y = i + offset
                ax.hlines(y, 0, change, lw=2.1, color=color)
                ax.scatter(change, y, color=color, marker=marker, s=39, zorder=3)
                label = f"{change:+.1f}%" if abs(change) >= .05 else "0.0%"
                ax.text(1.1, y, label, transform=ax.get_yaxis_transform(),
                        va="center", ha="center", color=color, weight="bold", fontsize=9.5)

    fig.text(.03, .72/height, "P × T = MPI ranks × threads per rank.    "
             "MiB estimates both buffers per thread.    Min is the step threshold for V3 to probe.",
             fontsize=10)
    fig.text(.03, .38/height, "Below 64 steps V2 runs baseline.    "
             "Below Min, V3 runs fixed combined on eligible layouts.    "
             "Time saved = 100 × (1 − V3 median / reference median).", color="#455d72", fontsize=10)
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
