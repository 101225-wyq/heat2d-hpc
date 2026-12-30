"""Plot the ratio of full-solve medians and the corresponding paired win count."""
import argparse
import csv
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

INK, GRID = "#132f48", "#dce5ed"
BATCHES = (("A", "#2263a0", "o", -.18), ("B", "#c55219", "s", .18))
CONTROLS = (("combined", "Fixed combined / V2"), ("legacy", "Adaptive V1 / V2"))


def load(directory):
    values, skipped = {}, {}
    with (directory/"summary.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            job = tuple(int(row[k]) for k in ("nx", "ny", "steps", "ranks", "threads"))
            batch = row["batch"]
            if min(job) <= 0 or (job, batch) in values:
                raise ValueError("invalid or duplicate configuration")
            t = float(row["adaptive_ms"])
            if not isfinite(t) or t <= 0:
                raise ValueError("invalid V2 median")
            record = {}
            for control, _ in CONTROLS:
                ratio = float(row[control+"_ms"])/t
                wins = int(row[control+"_wins"])
                if not isfinite(ratio) or ratio <= 0 or not 0 <= wins <= 8:
                    raise ValueError("invalid comparison")
                record[control] = ratio, wins
            values[job, batch] = record
            fallback = float(row["legacy_us"]) == float(row["adaptive_us"]) == 0
            if skipped.setdefault(job, fallback) != fallback:
                raise ValueError("inconsistent fallback across batches")
    jobs = list(skipped)
    if not jobs or values.keys() != {(job, b) for job in jobs for b, *_ in BATCHES}:
        raise ValueError("expected two batches per configuration")
    return jobs, values, skipped


def plot(directory, out):
    jobs, values, skipped = load(directory)
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "xtick.color": INK,
                         "ytick.color": INK, "font.size": 10})
    fig = plt.figure(figsize=(16, 3.25 + .72*len(jobs)))
    fig.text(.035, .93, "Heat2D    /    Adaptive scheduling V2", weight="bold", fontsize=21)
    fig.text(.035, .885, "Time stepping includes selection.   Ratios above 1 favor V2.   "
                         "Values below 1 favor the comparison strategy.", fontsize=11)
    for x, (batch, clr, marker, _) in zip((.764, .865), BATCHES):
        fig.text(x, .887, ("●" if marker == "o" else "■") + "  Batch " + batch,
                 color=clr, weight="bold", fontsize=11)

    # Use the same scale and job order for both panels.
    ratios = [v for group in values.values() for v, _ in group.values()]
    xmin, xmax = min(.90, min(ratios)-.025), max(1.10, max(ratios)+.025)
    top, bottom = .79, .152
    label_x = (.035, .128, .181)
    for x, name in zip(label_x, ("Interior", "Steps", "P × T")):
        fig.text(x, top+.022, name, weight="bold", fontsize=11)
    for i, (nx, ny, steps, ranks, threads) in enumerate(jobs):
        y = top - (i+.5)*(top-bottom)/len(jobs)
        size = f"{nx}²" if nx == ny else f"{nx} × {ny}"
        if skipped[jobs[i]]:
            size += " †"
        for x, label in zip(label_x, (size, str(steps), f"{ranks} × {threads}")):
            fig.text(x, y, label, va="center", fontsize=10.5)

    for x, (control, title) in zip((.235, .621), CONTROLS):
        ax = fig.add_axes((x, bottom, .245, top-bottom))
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(len(jobs)-.5, -.5)
        ax.set_yticks([])
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, linewidth=.8)
        ax.axvline(1, color=INK, linestyle="--", linewidth=1)
        fig.text(x, top+.022, title, fontsize=13, weight="bold")
        fig.text(x+.28, top+.022, "Ratio", ha="center", fontsize=10, weight="bold")
        fig.text(x+.334, top+.022, "V2 wins", ha="center", fontsize=10, weight="bold")
        for i, job in enumerate(jobs):
            if i % 2:
                ax.axhspan(i-.48, i+.48, color="#f1f5f9", zorder=-2)
            for batch, color, marker, offset in BATCHES:
                ratio, wins = values[job, batch][control]
                y = i + offset
                ax.hlines(y, 1, ratio, lw=2.1, color=color)
                ax.scatter(ratio, y, color=color, marker=marker, s=39, zorder=3)
                for dx, text in ((.28, f"{ratio:.3f}"), (.334, f"{wins}/8")):
                    ax.text(dx/.245, y, text, transform=ax.get_yaxis_transform(),
                            va="center", ha="center", color=color, weight="bold", fontsize=9.5)

    fig.text(.035, .071, "Ratio = comparison median time / V2 median time.   "
             "Wins count faster V2 solves in 8 matched rounds per batch.   "
             "P × T = MPI ranks × OpenMP threads per rank.", fontsize=10)
    if any(skipped.values()):
        fig.text(.035, .03, "†  Both adaptive versions used the baseline fallback.   "
                 "The fixed combined run still uses its own schedule.", color="#455d72", fontsize=10)
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
