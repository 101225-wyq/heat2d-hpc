"""Show inclusive speedups alongside the fraction of steps spent on each strategy."""
import argparse
import csv
from math import isfinite
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, PercentFormatter

INK, GRID = "#132f48", "#dce5ed"
BATCHES = ("A", "B")
MODES = ("baseline", "overlap", "combined", "adaptive")
STAGES = ("Selection prefix", "Baseline", "Equal overlap", "Shifted overlap", "Shifted + alternating")
PALETTE = ("#d4dee8", "#556b82", "#007967", "#4861b4", "#935081")


def load(path):
    def trial(row):
        job = tuple(int(row[k]) for k in ("nx", "ny", "steps", "ranks", "threads"))
        return job, row["batch"], int(row["repeat"])

    runs = {}
    with (path / "timings.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            times = runs.setdefault(trial(row), {})
            mode, value = row["mode"], float(row["seconds"])
            if mode in times or not isfinite(value) or value <= 0:
                raise ValueError("duplicate or invalid timing")
            if any(not 0 <= float(row[k]) <= 1e-12 for k in ("current_diff", "previous_diff")):
                raise ValueError("field mismatch")
            times[mode] = value

    jobs = list(dict.fromkeys(key[0] for key in runs))
    expected = {(job, batch, rep) for job in jobs for batch in BATCHES for rep in range(1, 9)}
    if not jobs or runs.keys() != expected or any(t.keys() != set(MODES) for t in runs.values()):
        raise ValueError("incomplete paired campaign")

    # One decision per epoch. Verify all ranks agree before counting the epoch once.
    epochs = {}
    with (path / "decisions.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key, rank = trial(row), int(row["rank"])
            group = epochs.setdefault((key, int(row["epoch"])), {})
            if key not in runs or rank in group:
                raise ValueError("unexpected or duplicate rank record")
            group[rank] = tuple(int(row[k]) for k in ("length", "prefix", "choice"))

    counts = {key: [0]*len(STAGES) for key in runs}
    for (key, _), group in epochs.items():
        if group.keys() != set(range(key[0][3])) or len(set(group.values())) != 1:
            raise ValueError("missing rank or inconsistent decision")
        length, prefix, choice = group[0]
        if not (0 <= prefix < length and 0 <= choice <= 3):
            raise ValueError("invalid step allocation")
        counts[key][0] += prefix
        counts[key][choice+1] += length - prefix
    if any(sum(values) != key[0][2] for key, values in counts.items()):
        raise ValueError("decisions do not cover the timed solve")

    speeds, fractions = {}, {}
    for job in jobs:
        for batch in BATCHES:
            keys = [(job, batch, rep) for rep in range(1, 9)]
            speeds[job, batch] = median(runs[k]["baseline"]/runs[k]["adaptive"] for k in keys)
            fractions[job, batch] = [sum(counts[k][i] for k in keys)/(8*job[2])
                                      for i in range(len(STAGES))]
    return jobs, speeds, fractions


def plot(path, out):
    jobs, speeds, fractions = load(path)
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "xtick.color": INK,
                         "ytick.color": INK, "font.size": 10})
    fig, (a, b) = plt.subplots(1, 2, figsize=(15, 3.5 + .72*len(jobs)), sharey=True,
                              gridspec_kw={"width_ratios": [1, 1.36]})
    fig.subplots_adjust(left=.24, right=.966, top=.794, bottom=.168, wspace=.26)
    fig.text(.035, .935, "Heat2D    /    Adaptive scheduling", weight="bold", fontsize=21)
    fig.text(.035, .889, "Time stepping includes strategy selection.   "
                        "Values above 1 favor adaptive scheduling.", fontsize=11)
    for x, text, clr in [(.737, "●  Batch A", "#2263a0"), (.851, "■  Batch B", "#cc5b23")]:
        fig.text(x, .891, text, color=clr, weight="bold", fontsize=11)

    a.set_ylim(len(jobs)-.48, -.52)
    a.set_xlim(min(.90, min(speeds.values())-.02), max(1.10, max(speeds.values())+.02))
    a.xaxis.set_major_locator(MaxNLocator(nbins=6))
    b.set_xlim(0, 1)
    b.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    for ax, title in [(a, "Paired median speedup"), (b, "Adaptive time steps by strategy")]:
        ax.set_title(title, loc="left", pad=14, fontsize=13, weight="bold")
        ax.set_yticks([])
        ax.tick_params(length=0, pad=6)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, linewidth=.8)
        for i in range(1, len(jobs), 2):
            ax.axhspan(i-.48, i+.48, color="#f1f5f9", zorder=-2)
    a.axvline(1, color=INK, linestyle="--", linewidth=1)
    # Figure coordinates for the label columns, data coordinates for each row.
    columns = (.037, .128, .183)
    for x, heading in zip(columns, ("Interior", "Steps", "P × T")):
        fig.text(x, .818, heading, weight="bold", fontsize=11)
    for i, job in enumerate(jobs):
        nx, ny, steps, p, t = job
        y = fig.transFigure.inverted().transform(a.transData.transform((1, i)))[1]
        size = f"{nx}²" if nx == ny else f"{nx} × {ny}"
        for x, label in zip(columns, (size, str(steps), f"{p} × {t}")):
            fig.text(x, y, label, va="center", fontsize=10.5)
        for batch, dy, color, marker in [("A", -.182, "#2263a0", "o"), ("B", .182, "#cc5b23", "s")]:
            value = speeds[job, batch]
            a.hlines(i+dy, 1, value, lw=2.1, color=color)
            a.scatter(value, i+dy, color=color, marker=marker, s=40, zorder=3)
            a.text(1.035, i+dy, f"{value:.3f}", va="center", transform=a.get_yaxis_transform(),
                   color=color, weight="bold", fontsize=9.5)
            left = 0
            for j, width in enumerate(fractions[job, batch]):
                if width:
                    b.barh(i+dy, width, left=left, height=.30, color=PALETTE[j])
                    if width >= .135:
                        b.text(left+width/2, i+dy, f"{width:.0%}", ha="center", va="center",
                               fontsize=8.5, color="white" if j else INK)
                left += width
    a.set_xlabel("Baseline time / adaptive time   ·   8 pairs per batch", labelpad=9)
    b.set_xlabel("Share of steps   ·   A above B in each pair", labelpad=9)
    fig.legend(handles=[Patch(facecolor=c, label=s) for c, s in zip(PALETTE, STAGES)],
               loc="lower center", bbox_to_anchor=(.5, .048), ncol=5, frameon=False)
    fig.text(.5, .023, "P × T = MPI ranks × threads per rank.   "
             "The selection prefix advances the field. Each step counts once across all ranks.",
             ha="center", color="#455d72", fontsize=9.5)
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
