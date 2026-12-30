"""Compare DRNR timing and diagnostic slowest-worker counts across CPU permutations."""
import argparse
import csv
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, TEAL
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

IDS = range(8)
TAIL = 10
SHADE = LinearSegmentedColormap.from_list("tail", ["#f1f6fa", "#7ec9cd", "#177879", "#06494f"])


def drnr(path, required):
    with path.open(newline="") as f:
        reader = csv.DictReader(f, strict=True)
        names = reader.fieldnames or []
        if len(names) != len(set(names)) or not {"layout", *required} <= set(names):
            raise ValueError(f"invalid header in {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"invalid row at {path}:{reader.line_num}")
            if row["layout"] == "DRNR":
                yield row


def load(directory):
    timing, cells = {}, {}
    for row in drnr(directory/"summary.csv", ("mask", "median_ms", "p90_ms")):
        mask = int(row["mask"])
        mid, high = float(row["median_ms"]), float(row["p90_ms"])
        if mask in timing or not (0 < mid <= high and isfinite(high)):
            raise ValueError(f"invalid DRNR timing for mask {mask}")
        timing[mask] = mid, high
    if set(timing) != set(IDS):
        raise ValueError("expected all eight DRNR bindings")

    for row in drnr(directory/"cells.csv", ("rank", "thread", "cpu", "tail_hits", "tail_samples")):
        rank, thread, cpu = (int(row[k]) for k in ("rank", "thread", "cpu"))
        key = 2*rank+thread, cpu
        count = int(row["tail_hits"])
        if (key in cells or not 0 <= rank < 4 or thread not in (0, 1) or cpu < 0
                or not 0 <= count <= TAIL or int(row["tail_samples"]) != TAIL):
            raise ValueError(f"invalid DRNR cell {key}")
        cells[key] = count
    cpus = sorted({c for _, c in cells})
    if len(cpus) != 8 or len(cells) != 64 or sum(cells.values()) != 8*TAIL:
        raise ValueError("expected 8×8 DRNR cells with 80 slowest workers")
    return timing, cpus, [[cells[i, c] for c in cpus] for i in IDS]


def time_panel(ax, timing, limit):
    ax.set(xlim=(0, limit), ylim=(7.5, -.5))
    ax.axis("off")

    def label(x, y, text, color=MUTED, bold=False):
        ax.text(x*limit, y, text, ha="center", va="center", color=color, size=11,
                weight="bold" if bold else "normal")

    for x, name in ((-.38, "编号"), (-.24, "异或值"), (-.093, "互换")):
        label(x, -1, name, MUTED, True)
    label(1.10, -1, "中位数", BLUE, True)
    label(1.28, -1, "P90", TEAL, True)
    label(.5, -1, f"推进耗时  /  0 至 {limit:g} ms")
    for i in IDS:
        mid, high = timing[i]
        label(-.38, i, str(i), INK, True)
        label(-.24, i, str(i//2))
        label(-.093, i, "是" if i%2 else "否")
        ax.hlines(i, 0, limit, color="#eaf1f6", lw=2)
        ax.hlines(i, mid, high, color="#89acb7", lw=3)
        ax.plot(mid, i, "o", ms=8, color=BLUE)
        ax.plot(high, i, "D", ms=7, color=TEAL)
        label(1.10, i, f"{mid:.3f}", BLUE, True)
        label(1.28, i, f"{high:.3f}", TEAL, True)


def heat_panel(ax, cpus, rows):
    ax.axis("off")
    ax.imshow(rows, cmap=SHADE, vmin=0, vmax=TAIL, interpolation="nearest", aspect="auto")

    def label(x, y, text, color=MUTED, bold=False):
        ax.text(x, y, text, ha="center", va="center", color=color, size=11,
                weight="bold" if bold else "normal")

    label(-1.32, -1, "进程 / 线程")
    label(8.05, -1, "合计")
    label(-1.32, 8.06, "CPU 合计", INK, True)
    for i in IDS:
        label(-1.32, i, f"{i//2} / {i%2}", INK, True)
        label(i, -1, f"CPU {cpus[i]}")
        label(8.05, i, str(sum(rows[i])), TEAL, True)
        label(i, 8.06, str(sum(row[i] for row in rows)), TEAL, True)
        ax.axvline(i+.5, color="white", lw=1.2)
        ax.axhline(i+.5, color="white", lw=2.8 if i%2 else 1.2)
        for j, n in enumerate(rows[i]):
            label(j, i, str(n), "white" if n >= 6 else INK if n else "#728697", n > 0)
    label(8.05, 8.06, str(8*TAIL), INK, True)


def compare(first, repeat, output):
    if first.resolve() == repeat.resolve() or output.suffix.lower() != ".png":
        raise ValueError("use two distinct campaign directories and a PNG output")
    rounds = (load(first), load(repeat))
    if rounds[0][1] != rounds[1][1]:
        raise ValueError("different CPU sets")
    limit = int(2*max(p for data, _, _ in rounds for _, p in data.values())+1)/2
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16, 12), facecolor="white")

    def text(x, y, value, size=11.5, color=MUTED, bold=False, ha="left"):
        fig.text(x, y, value, fontsize=size, color=color, ha=ha, va="center",
                 weight="bold" if bold else "normal")

    text(.03, .958, "Heat2D    /    交换 CPU 绑定后，哪条线程计算最慢？", 20, INK, True)
    text(.97, .958, "DRNR    ·    direct    ·    256 × 256 个区间    ·    96 步", 12, INK, True, "right")
    text(.03, .914, "4 个 MPI 进程 × 每进程 2 个 OpenMP 线程。将进程号与“异或值”按位异或，得到 CPU 对编号。“互换”表示各进程内两条线程交换 CPU。编号 0 为原始绑定。")
    for y in (.886, .54, .116):
        fig.add_artist(Line2D([.03, .97], [y, y], color=GRID, lw=1, transform=fig.transFigure))
    for j, (timing, cpus, rows) in enumerate(rounds):
        x = .03+.484*j
        title = ("首轮", "复测")[j]
        text(x, .851, f"{title}    /    常规推进耗时", 14, INK, True)
        time_panel(fig.add_axes([x+.110, .562, .256, .227]), timing, limit)
        text(x, .504, f"{title}    /    慢轮中累计计算最久的线程  ·  次", 14, INK, True)
        heat_panel(fig.add_axes([x+.070, .168, .333, .272]), cpus, rows)
    text(.03, .080, "每种绑定有 16 个独立作业，共 96 次常规计时与 96 次诊断。取推进最慢的 10 次诊断，逐次标记累计计算时间最长的线程。每格 0 至 10 次，越深代表出现越多。")
    text(.03, .044, "横向看同一线程在不同 CPU 上的表现，纵向看同一 CPU 上的不同线程。CPU 编号来自 WSL。常规计时与诊断分别运行，慢轮不一定重合。")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("repeat", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        compare(args.first, args.repeat, args.output)
    except (OSError, csv.Error, RuntimeError, ValueError) as exc:
        parser.error(str(exc))
