"""Plot Heat2D strong scaling and the separate MPI phase measurements."""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter


SIZES = (1024, 2048, 3072)
WORKERS = (1, 2, 4, 8, 16)
STYLES = {
    "omp_simd_local": ("OpenMP + SIMD, local swap", "#007b77", "-", "^"),
    "mpi": ("MPI", "#213851", "--", "o"),
    "mpi_simd": ("MPI + SIMD", "#6c52b3", "-", "D"),
}
PHASES = (
    ("compute_s", "Compute", "#6083a4"),
    ("exchange_s", "MPI_Sendrecv including wait", "#d77d2b"),
    ("other_s", "Other", "#ced8e2"),
)


def read_data(directory):
    speed, steps, shares = {}, {}, {}
    with (directory / "summary.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            v = row["variant"]
            if v not in STYLES:
                continue
            n, p = int(row["n"]), int(row["p"])
            key = n, p, v
            count, ratio = int(row["steps"]), float(row["speedup"])
            if (key in speed or count < 1 or steps.setdefault(n, count) != count
                    or not math.isfinite(ratio) or ratio <= 0):
                raise ValueError(f"invalid or duplicate speedup {key}")
            speed[key] = ratio
    expected = {(n, p) for n in SIZES for p in WORKERS}
    if set(speed) != {(n, p, v) for n, p in expected for v in STYLES}:
        raise ValueError("expected all three solvers at each size and worker count")

    with (directory / "phases.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            n, p = key = int(row["n"]), int(row["p"])
            total, fraction = float(row["profile_s"]), float(row["exchange_fraction"])
            times = [float(row[field]) for field, _, _ in PHASES]
            if (key in shares or int(row["steps"]) != steps[n]
                    or not math.isfinite(total) or total <= 0
                    or not all(math.isfinite(x) and x >= 0 for x in times)
                    or not math.isclose(sum(times), total, rel_tol=1e-6, abs_tol=1e-10)
                    or not 0 <= fraction <= 1
                    or not math.isclose(times[1] / total, fraction, abs_tol=1e-6)):
                raise ValueError(f"invalid or duplicate MPI phase breakdown {key}")
            shares[key] = [x / total for x in times]
    if set(shares) != expected:
        raise ValueError("expected one MPI phase breakdown per size and worker count")
    return speed, steps, shares


def plot(directory):
    speed, steps, shares = read_data(directory)
    fig, axes = plt.subplots(2, 3, figsize=(14, 8.7))
    fig.subplots_adjust(left=.07, right=.98, top=.80, bottom=.12, hspace=.77, wspace=.23)
    ink, muted = "#213851", "#536578"
    fig.suptitle("Heat2D    /    Strong scaling and MPI communication", y=.965,
                 size=18, weight="bold", color=ink)
    x = range(len(WORKERS))
    for ax in axes.flat:
        ax.set_xticks(x, [str(p) for p in WORKERS])
        ax.set_xlim(-.5, len(WORKERS)-.5)
        ax.tick_params(colors=muted, labelsize=10)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dfe6ec", lw=.8)
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#aebec8")

    for n, top, bottom in zip(SIZES, *axes):
        top.set_title(f"{n}² interior points    /    {steps[n]} steps", loc="left",
                      weight="bold", color=ink, pad=10)
        for v, (label, color, style, marker) in STYLES.items():
            top.plot(x, [speed[n, p, v] for p in WORKERS], color=color, label=label,
                     ls=style, marker=marker, lw=2, ms=6, mfc="none", mew=1.5)
        top.axhline(1, label="Optimized serial (1×)", color="#74889b", ls=":", lw=1.8)
        top.yaxis.set_major_locator(MaxNLocator(nbins=5))
        top.set_ylim(bottom=0)
        top.set_xlabel("Threads or MPI ranks", color=muted)

        base = [0.0] * len(WORKERS)
        for i, (_, label, color) in enumerate(PHASES):
            values = [shares[n, p][i] for p in WORKERS]
            bottom.bar(x, values, bottom=base, color=color, label=label, width=.65)
            base = [a+b for a, b in zip(base, values)]
        for j, p in enumerate(WORKERS):
            share = shares[n, p][1]
            label = "<0.1%" if 0 < share < .001 else f"{share:.1%}"
            bottom.text(j, 1.03, label, color="#9d5014", ha="center", va="bottom",
                        fontsize=10, weight="bold")
        bottom.set_ylim(0, 1.13)
        bottom.set_yticks([0, .25, .5, .75, 1])
        bottom.yaxis.set_major_formatter(PercentFormatter(1))
        bottom.set_xlabel("MPI ranks", color=muted)

    axes[0, 0].set_ylabel("Speedup (×)", color=ink)
    axes[1, 0].set_ylabel("Share of elapsed time", color=ink)
    fig.text(.5, .458, "MPI + SIMD    /    Time breakdown on the slowest rank",
             ha="center", size=14, color=ink, weight="bold")
    for ax, y, cols in ((axes[0, 0], .895, 4), (axes[1, 0], .448, 3)):
        fig.legend(*ax.get_legend_handles_labels(), frameon=False, loc="upper center",
                   bbox_to_anchor=(.5, y), ncol=cols, columnspacing=2)
    fig.text(.5, .033, "The lower panels use separate profiling runs.  "
             "Labels show the fraction of elapsed time spent in MPI_Sendrecv.",
             ha="center", color=muted, size=10)
    fig.savefig(directory / "unified.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    try:
        plot(parser.parse_args().directory)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))
