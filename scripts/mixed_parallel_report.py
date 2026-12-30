"""Validate the mixed-boundary benchmark and replay block-paired statistics."""
import argparse
import csv
from collections import Counter
from itertools import permutations, product
from math import isfinite
from pathlib import Path
from statistics import median, quantiles

HEADER = "block position backend workers N steps layout seconds max_current max_previous".split()
SIZES = (256, 1024)
STEPS = 96
LAYOUTS = ("DDDD", "NNNN", "RRRR", "DRNR")
BACKENDS = ("serial", "openmp", "mpi")


def read(path):
    samples = {key: {} for key in product(SIZES, LAYOUTS, BACKENDS)}
    workers = {"serial": 1}
    positions = {}
    with path.open(newline="") as f:
        reader = csv.reader(f, strict=True)
        if next(reader, None) != HEADER:
            raise ValueError("unexpected benchmark header")
        for line, raw in enumerate(reader, 2):
            if len(raw) != len(HEADER):
                raise ValueError(f"line {line}: wrong number of columns")
            block, position, count, n, steps = map(int, (raw[0], raw[1], *raw[3:6]))
            backend, layout = raw[2], raw[6]
            seconds, current, previous = map(float, raw[7:])
            key = n, layout, backend
            if (key not in samples or steps != STEPS or not 1 <= block <= 12
                    or block in samples[key] or position not in (1, 2, 3)
                    or count <= 0 or workers.setdefault(backend, count) != count):
                raise ValueError(f"line {line}: duplicate or invalid configuration")
            if positions.setdefault(block, {}).setdefault(backend, position) != position:
                raise ValueError(f"line {line}: inconsistent backend position within block")
            if (not isfinite(seconds*1000) or seconds <= 0
                    or not 0 <= current <= 1e-12 or not 0 <= previous <= 1e-12):
                raise ValueError(f"line {line}: invalid elapsed time or two-layer error")
            samples[key][block] = seconds, current, previous

    blocks = range(1, len(positions)+1)
    if len(blocks) not in (6, 12) or any(set(cases) != set(blocks) for cases in samples.values()):
        raise ValueError("expected 6 or 12 consecutive blocks, each with all 24 cases")
    if workers["openmp"] != workers["mpi"]:
        raise ValueError("the thread count must equal the MPI rank count")
    # Each block has a single backend order shared by all sizes and layouts.
    orders = Counter(tuple(order[b] for b in BACKENDS) for order in positions.values())
    if any(orders[order] != len(blocks)//6 for order in permutations((1, 2, 3))):
        raise ValueError("expected all six backend orders equally often")
    return samples, workers, blocks


def summarize(samples, workers, blocks):
    rows = []
    for (n, layout, backend), cases in samples.items():
        times = [cases[i][0] for i in blocks]
        # Divide within each block first, preserving the matched comparisons.
        speed = [samples[n, layout, "serial"][i][0]/cases[i][0] for i in blocks]
        ratio = [cases[i][0]/samples[n, "DDDD", backend][i][0] for i in blocks]
        mid, high = median(times)*1000, quantiles(times, n=10, method="inclusive")[-1]*1000
        if not all(isfinite(x) and x > 0 for x in (mid, high, *speed, *ratio)):
            raise ValueError("non-finite or unrepresentable statistic")
        rows.append(dict(N=n, steps=STEPS, layout=layout, backend=backend,
                         workers=workers[backend], blocks=len(blocks),
                         median_ms=mid, p90_ms=high, median_speedup=median(speed),
                         median_ratio_dddd=median(ratio), faster_than_dddd=sum(x < 1 for x in ratio),
                         max_current=max(v[1] for v in cases.values()),
                         max_previous=max(v[2] for v in cases.values())))
    return rows


def plot(rows, output):
    from batch_plot import font
    from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    data = {(r["N"], r["layout"], r["backend"]): r for r in rows}
    counts = {r["backend"]: r["workers"] for r in rows}
    colors, shapes = (BLUE, TEAL, RUST), ("o", "s", "^")
    labels = ("串行", f"OpenMP  {counts['openmp']} 线程", f"MPI  {counts['mpi']} 进程")
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16, 8.7), facecolor="white")

    def text(x, y, label, size=11, color=INK, right=False, bold=False):
        fig.text(x, y, label, fontsize=size, color=color, va="center",
                 ha="right" if right else "left", weight="bold" if bold else "normal")

    text(.033, .944, "Heat2D    /    四种边界布局下的 96 步推进耗时", 21, bold=True)
    text(.033, .885, f"每种配置 {rows[0]['blocks']} 个区组    ·    标记为中位数，短竖线为 P90    ·    "
         "两图横轴刻度不同", color=MUTED)
    handles = [Line2D([], [], color=c, marker=m, ls="", ms=8, label=label)
               for c, m, label in zip(colors, shapes, labels)]
    fig.legend(handles=handles, ncol=3, loc="center right", bbox_to_anchor=(.976, .918),
               fontsize=12, frameon=False, handlelength=1, columnspacing=1.4, labelcolor=INK)

    bottom, height = .205, .552
    for x, n in zip((.034, .525), SIZES):
        text(x, .809, f"每轴 {n} 个区间", 15, bold=True)
        text(x+.064, .765, "推进耗时（ms）", color=MUTED)
        for offset, heading in zip((.315, .378, .441), ("中位数", "P90", "加速比")):
            text(x+offset, .765, heading, right=True, bold=True)

        ax = fig.add_axes([x+.064, bottom, .193, height])
        max_ms = max(r["p90_ms"] for r in rows if r["N"] == n)
        ax.set(xlim=(0, 1.06*max_ms), ylim=(15.5, -.5), yticks=[])
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, lw=.8)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, labelsize=10, colors=MUTED)
        for index, layout in enumerate(LAYOUTS):
            center = index*4+1.5
            text(x, bottom+height*(15.5-center)/16, layout, 12, bold=True)
            if index:
                ax.axhline(center-2, lw=.8, color=GRID)
            for offset, backend, color, marker in zip((-1, 0, 1), BACKENDS, colors, shapes):
                row = data[n, layout, backend]
                y = center+offset
                mid, high = row["median_ms"], row["p90_ms"]
                ax.hlines(y, mid, high, color=color, lw=2.4, alpha=.8)
                ax.plot(high, y, "|", color=INK, ms=12, mew=1.5, zorder=4)
                ax.plot(mid, y, marker, ms=7, color=color)
                fy = bottom+height*(15.5-y)/16
                text(x+.315, fy, f"{mid:.3f}", color=color, right=True, bold=True)
                text(x+.378, fy, f"{high:.3f}", right=True)
                text(x+.441, fy, f"{row['median_speedup']:.2f}×",
                     color=MUTED if backend == "serial" else INK, right=True)

    text(.034, .112, "边界按左、右、下、上排列。D 为恒温，N 为指定外法向梯度，R 为对流换热。"
         "加速比为同区组、同网格、同布局下串行耗时除以该后端耗时的中位数。", color=MUTED)
    text(.034, .062, "MPI 取各进程的最大推进耗时，包含 Halo 交换。计时不含启动、初值分发与结果汇集。", color=MUTED)
    fig.savefig(output, dpi=140)
    plt.close(fig)


def report(source, output, *, draw=False):
    rows = summarize(*read(source))
    output.mkdir(parents=True, exist_ok=True)
    summary = output/"summary.csv"
    if source.resolve() in {summary.resolve(), (output/"performance.png").resolve()}:
        raise ValueError("output would overwrite original timings")
    with summary.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if draw:
        plot(rows, output/"performance.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    try:
        report(args.records, args.output, draw=args.plot)
    except (OSError, csv.Error, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
