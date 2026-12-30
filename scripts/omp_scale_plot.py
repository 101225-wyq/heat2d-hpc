"""Render OpenMP strong scaling and a separate two-buffer bandwidth comparison."""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


SIZES = (1024, 2048, 3072)
THREADS = (1, 2, 4, 8, 16, 32)
STYLES = {
    "omp": ("OpenMP", "#213851", "-", "o"),
    "local": ("OpenMP + local swap", "#ba5b12", "--", "s"),
    "simd": ("OpenMP + SIMD", "#6c52b3", "-.", "D"),
    "simd_local": ("OpenMP + SIMD + local swap", "#007b77", "-", "^"),
}


def read_summary(path):
    speed, stream, steps = {}, {}, {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            if row["placement"] != "spread":
                continue
            n, p, v = int(row["n"]), int(row["threads"]), row["variant"]
            key = n, p, v
            if key in speed:
                raise ValueError(f"duplicate row {key}")
            count = int(row["steps"])
            if count < 1 or steps.setdefault(n, count) != count:
                raise ValueError(f"inconsistent workload for {n}")
            s, b = float(row["speedup"]), float(row["stream_gbs"])
            if not all(math.isfinite(x) and x > 0 for x in (s, b)):
                raise ValueError(f"invalid speedup or bandwidth for {key}")
            if not math.isclose(stream.setdefault((n, p), b), b):
                raise ValueError(f"inconsistent stream bandwidth for {key}")
            speed[key] = s
    if set(speed) != {(n, p, v) for n in SIZES for p in THREADS for v in STYLES}:
        raise ValueError("expected the full spread sweep across three sizes and six teams")
    return speed, stream, steps


def plot(directory):
    speed, stream, steps = read_summary(directory / "summary.csv")
    fig, panels = plt.subplots(2, 2, figsize=(12, 8.5))
    fig.subplots_adjust(left=.08, right=.975, top=.795, bottom=.125, hspace=.55, wspace=.22)
    fig.suptitle("Heat2D    /    OpenMP strong scaling", y=.966, fontsize=18,
                 weight="bold", color="#213851")
    fig.text(.5, .9, "Spread placement   •   Speedup relative to serial auto256_blocked8",
             ha="center", color="#536578", size=11)

    axes = list(panels.flat)
    for ax in axes:
        ax.set_xscale("log", base=2)
        ax.set_xticks(THREADS, [str(t) for t in THREADS])
        ax.set_xlabel("Threads", color="#405065")
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dfe6ec", linewidth=.8)
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#aebec8")
        ax.tick_params(colors="#405065", labelsize=10)

    for n, ax in zip(SIZES, axes):
        ax.set_title(f"{n}² interior points    /    {steps[n]} steps", loc="left",
                     color="#213851", weight="bold", pad=9)
        ax.set_ylabel("Speedup (×)")
        ax.axhline(1, color="#8597a4", ls=":", lw=1.2)
        for v, (name, color, style, marker) in STYLES.items():
            ax.plot(THREADS, [speed[n, p, v] for p in THREADS], label=name, color=color,
                    ls=style, marker=marker, lw=2, ms=6, mfc="none", mew=1.5)
        ax.set_ylim(bottom=0)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper center",
               bbox_to_anchor=(.5, .887), ncol=4, columnspacing=1.7)

    ax = axes[-1]
    ax.set_title("Two-buffer stream", loc="left", color="#213851", weight="bold", pad=9)
    ax.set_ylabel("Logical bandwidth (GB/s)")
    for n, color, marker in zip(SIZES, ("#125c95", "#a52556", "#52731f"), "oDs"):
        ax.plot(THREADS, [stream[n, p] for p in THREADS], label=f"{n}²", color=color,
                marker=marker, lw=2, ms=6, mew=1.4, mfc="none")
    ax.set_ylim(bottom=0)
    ax.legend(loc="lower right", bbox_to_anchor=(1.01, 1.015), borderaxespad=0, frameon=False,
              ncol=3, handletextpad=.4, handlelength=1.4, columnspacing=.9, fontsize=9)
    fig.text(.5, .031, "Median times   •   Dotted lines mark 1×   •   "
             "Independent stream uses 8 B read + 8 B written per element",
             ha="center", color="#536578", size=10)
    fig.savefig(directory / "scaling.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        plot(args.directory)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))
