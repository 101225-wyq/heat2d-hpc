"""Compare the four halo exchange schedules at matched MPI rank counts."""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


SIZES = (1024, 2048, 3072)
RANKS = (1, 2, 4, 8, 16)
STYLES = {
    "blocking": ("Blocking Sendrecv", "#213851", ":", "o"),
    "immediate": ("Immediate wait", "#c06210", "--", "s"),
    "split": ("Immediate wait, interior first", "#6c52b3", "-.", "D"),
    "overlap": ("Overlap, interior first", "#007b77", "-", "^"),
}


def read_summary(path):
    steps, times, speed, mpi_us = {}, {}, {}, {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            n, p, v = key = int(row["n"]), int(row["p"]), row["variant"]
            count = int(row["steps"])
            if key in speed or count < 1 or steps.setdefault(n, count) != count:
                raise ValueError(f"duplicate case or inconsistent workload {key}")
            lo, t, hi, ratio, post, wait, compute, total = (
                float(row[k]) for k in ("min_s", "median_s", "max_s", "speedup",
                                        "post_s", "wait_s", "compute_s", "profile_s"))
            if (not all(math.isfinite(x) for x in (lo, t, hi, ratio, post, wait, compute, total))
                    or not 0 < lo <= t <= hi or ratio <= 0 or total <= 0
                    or min(post, wait, compute) < 0 or (v == "blocking" and post != 0)
                    or post + wait + compute > total * (1 + 1e-6) + 1e-10):
                raise ValueError(f"invalid times or speedup {key}")
            times[key], speed[key] = t, ratio
            mpi_us[key] = (post + wait) * 1e6 / count
    if set(speed) != {(n, p, v) for n in SIZES for p in RANKS for v in STYLES}:
        raise ValueError("expected four variants for every size and rank count")
    for (n, p, v), value in speed.items():
        if not math.isclose(value, times[n, p, "blocking"] / times[n, p, v], rel_tol=1e-5):
            raise ValueError(f"incorrect Sendrecv baseline for {n}, {p}, {v}")
    return steps, speed, mpi_us


def plot(directory):
    steps, speed, mpi_us = read_summary(directory / "summary.csv")
    ink, muted = "#213851", "#536578"
    fig, axes = plt.subplots(2, 3, figsize=(14, 8.6))
    fig.subplots_adjust(left=.075, right=.98, top=.79, bottom=.13, hspace=.76, wspace=.24)
    fig.suptitle("Heat2D    /    MPI halo exchange and computation overlap",
                 y=.965, size=18, weight="bold", color=ink)
    x = range(len(RANKS))
    lo, hi = min(speed.values()), max(speed.values())
    margin = max(.05, .1 * (hi - lo))
    for n, top, bottom in zip(SIZES, *axes):
        top.set_title(f"{n}² interior points    /    {steps[n]} steps", loc="left",
                      weight="bold", color=ink, pad=11)
        for ax, values in ((top, speed), (bottom, mpi_us)):
            ax.set_xticks(x, [str(p) for p in RANKS])
            ax.set_xlim(-.2, len(RANKS)-.8)
            ax.set_xlabel("MPI ranks", color=muted)
            ax.tick_params(colors=muted, labelsize=10)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#dfe6ec", lw=.8)
            ax.spines[["right", "top"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#aebec8")
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
            for v, (label, color, style, marker) in STYLES.items():
                ax.plot(x, [values[n, p, v] for p in RANKS], label=label, color=color,
                        ls=style, marker=marker, lw=2, ms=6, mfc="none", mew=1.5)
        top.set_ylim(max(0, lo-margin), hi+margin)
        bottom.set_ylim(bottom=0)

    axes[0, 0].set_ylabel("Speedup vs. Sendrecv (×)", color=ink)
    axes[1, 0].set_ylabel("MPI time per step (µs)", color=ink)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), frameon=False, loc="upper center",
               bbox_to_anchor=(.5, .9), ncol=4, columnspacing=2)
    fig.text(.5, .464, "Time inside MPI calls    /    Separate profiling runs",
             ha="center", size=14, color=ink, weight="bold")
    fig.text(.5, .424, "Blocking uses Sendrecv time.  Nonblocking includes Irecv, Isend and Waitall.",
             ha="center", color=muted, fontsize=10.5)
    fig.text(.5, .033, "Speedup compares median solver times at the same rank count.  "
             "MPI call times include waiting for neighbours.", ha="center", color=muted)
    fig.savefig(directory / "overlap.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        plot(args.directory)
    except (OSError, ValueError, KeyError, TypeError) as err:
        parser.error(str(err))
