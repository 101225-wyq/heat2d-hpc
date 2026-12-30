"""Plot the six Heat2D kernels and the single-thread empirical Roofline."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter
import numpy as np

# Name, color, line, marker. Open markers keep coincident runs visible.
STYLES = {
    "scalar":        ("Scalar", "#687681", ":", "v"),
    "baseline":      ("Original", "#213851", "-", "o"),
    "auto256":       ("Auto 256", "#6c52b3", "--", "s"),
    "avx2":          ("AVX2", "#007b77", "-", "^"),
    "blocked8":      ("Original + block 8", "#ba5b12", "-.", "D"),
    "avx2_blocked8": ("AVX2 + block 8", "#a52556", "-", "x"),
}
INTENSITY = 9 / 16


def read_summary(path):
    data = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["variant"], int(row["n"])
            if key in data:
                raise ValueError(f"duplicate row {key}")
            data[key] = row
    sizes = sorted({n for _, n in data})
    if not {32, 768, 3072}.issubset(sizes) or set(data) != {(v, n) for v in STYLES for n in sizes}:
        raise ValueError("expected a complete set of six kernels and all Roofline examples")

    def values(column, variant="avx2"):
        result = np.array([float(data[variant, n][column]) for n in sizes])
        if not np.all(np.isfinite(result) & (result > 0)):
            raise ValueError(f"invalid {column} for {variant}")
        return result

    return sizes, values


def panels(title):
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.7))
    fig.subplots_adjust(left=.065, right=.98, wspace=.19, top=.73, bottom=.20)
    fig.suptitle(title, y=.96, size=17, weight="bold", color="#213851")
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dfe6ec", linewidth=.8)
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#aebec8")
        ax.tick_params(colors="#405065", labelsize=10)
    return fig, axes


def working_axis(ax, ylabel):
    ax.set_xscale("log", base=2)
    ax.set_xticks([1/32, 1/8, .5, 2, 8, 32, 128],
                  ["1/32", "1/8", "0.5", "2", "8", "32", "128"])
    ax.set(xlabel="Two temperature buffers (MiB)", ylabel=ylabel)
    for x, label in [(1/32, "L1d"), (1, "L2"), (32, "L3")]:
        ax.axvline(x, color="#aebec8", ls=":", zorder=0)
        ax.text(x, 1.03, label, transform=ax.get_xaxis_transform(),
                color="#536578", ha="center", fontsize=9)


def plot_working(directory, values):
    fig, (a, b) = panels("Heat2D    /    Single-thread performance across working sets")
    x = values("working_mib")
    for ax, column, label in [(a, "gflops", "Throughput (GFLOP/s)"),
                              (b, "speedup", "Speedup relative to original (×)")]:
        working_axis(ax, label)
        for variant, (name, color, ls, marker) in STYLES.items():
            ax.plot(x, values(column, variant), ls=ls, marker=marker, label=name,
                    color=color, lw=1.9, ms=6, mew=1.4, mfc="none")
        ax.set_ylim(bottom=0)
    fig.legend(*a.get_legend_handles_labels(), ncol=6, frameon=False,
               loc="upper center", bbox_to_anchor=(.52, .894), columnspacing=1.6)
    fig.text(.5, .04, "Median times • 9 FLOP per update • Vertical guides show nominal cache capacities.",
             ha="center", color="#536578")
    fig.savefig(directory / "working_set.png", dpi=160)
    plt.close(fig)


def plot_roof(directory, sizes, values):
    fig, (a, b) = panels("Heat2D    /    Single-thread empirical Roofline")
    bandwidth, compute = values("stream_gbs"), values("compute_gflops")
    model, measured = values("model_gflops"), values("gflops")
    if not np.allclose(model, np.minimum(compute, INTENSITY * bandwidth), rtol=1e-5):
        raise ValueError("model_gflops differs from the 9/16 logical traffic model")
    a.set(xscale="log", yscale="log", xlabel="Arithmetic intensity (FLOP / logical byte)",
          ylabel="Throughput (GFLOP/s)")
    a.axvline(INTENSITY, color="#536578", ls=":", lw=1.2)
    # Use concentric outlines so close observations remain at the true x coordinate.
    for n, color, marker, ms in [(32, "#007b77", "o", 16), (768, "#6c52b3", "s", 9),
                                 (3072, "#ba5b12", "D", 4)]:
        i = sizes.index(n)
        knee = compute[i] / bandwidth[i]
        x = np.array([min(knee / 2, 1/32), knee, max(8, knee * 2)])
        a.plot(x, np.minimum(compute[i], x * bandwidth[i]), color=color, lw=2)
        a.plot(INTENSITY, measured[i], marker, ms=ms, mfc="none", mew=1.9, zorder=5,
               color=color, label=f"{n}²   {measured[i]:.2f}")
    a.set_xticks([1/32, 1/8, INTENSITY, 2, 8], ["1/32", "1/8", "9/16", "2", "8"])
    a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    for axis in (a.xaxis, a.yaxis):
        axis.set_minor_formatter(NullFormatter())
    working_axis(b, "Throughput (GFLOP/s)")
    x = values("working_mib")
    b.plot(x, model, "--D", color="#ba5b12", label="Model at 9/16", lw=2, ms=5)
    for v in ("baseline", "auto256", "avx2"):
        name, color, _, marker = STYLES[v]
        b.plot(x, values("gflops", v), marker=marker, color=color, label=name, lw=2, ms=5)
    b.set_ylim(bottom=0)
    for ax in (a, b):
        ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.10), frameon=False, ncol=4,
                  columnspacing=1, handletextpad=.4, fontsize=9)
    fig.text(.5, .04, "Left markers show measured AVX2 GFLOP/s.  Lines use stream bandwidth and register arithmetic.  "
             "16 B/update assumes ideal reuse.", ha="center", color="#536578")
    fig.savefig(directory / "roofline.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    try:
        sizes, values = read_summary(folder / "summary.csv")
        plot_roof(folder, sizes, values)
        plot_working(folder, values)
    except (OSError, KeyError, ValueError) as error:
        parser.error(str(error))
