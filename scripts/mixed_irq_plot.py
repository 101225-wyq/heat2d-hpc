"""Render uninstrumented timing separately from the sparse WSL and Hyper-V observations."""
import argparse
import csv
from math import ceil, isclose, isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

MODES = ("direct", "direct-wide", "direct-tuned")
PHASES = ("profile", "replica")
LEVELS = ("thin", "watch")
GROUPS = ("gap", "ordinary")
COUNTS = ("n", "spikes", "gap", "cycles", "paused", "uncertain")


def select(path, keys, fields, **filters):
    data = {}
    for row in read(path, (*keys, *fields, *filters)):
        if all(row[k] == val for k, val in filters.items()):
            key = tuple(row[k] for k in keys)
            if key in data:
                raise ValueError(f"duplicate {key} in {path}")
            data[key] = row
    return data


def timing(folder):
    data = select(folder/"performance.csv", ("phase", "mode"),
                  ("jobs", "solves", "median_ms", "p90_ms", "max_error"), baseline="direct")
    values = []
    for phase in ("first", "repeat"):
        group = []
        for mode in MODES:
            r = data[phase, mode]
            m, q = float(r["median_ms"]), float(r["p90_ms"])
            if (not 0 < m <= q or not isfinite(q) or not 0 <= float(r["max_error"]) <= 1e-12
                    or (int(r["jobs"]), int(r["solves"])) != (60, 240)):
                raise ValueError(f"invalid timing for {phase}, {mode}")
            group.append((m, q))
        values.append(group)
    return values


def diagnostics(folder):
    hits = select(folder/"spikes.csv", ("phase", "level"), COUNTS,
                  mode="direct", threshold_us="20")
    overhead = select(folder/"overhead.csv", ("phase", "level"), ("median_ms", "median_pct"),
                      mode="direct")
    pairs = select(folder/"matched.csv", ("phase", "group"),
                   ("pairs", "nonzero_irq", "irq_window_us", "host_window_us"),
                   mode="direct", level="watch")
    totals, changes, windows = {}, {}, {}
    for phase in PHASES:
        base = float(overhead[phase, "off"]["median_ms"])
        for level in LEVELS:
            key = phase, level
            n, h, *parts = [int(hits[key][k]) for k in COUNTS]
            if n <= 0 or h > n or sum(parts) != h or min(parts) < 0:
                raise ValueError(f"invalid spike counts for {key}")
            totals[key] = [n, h, *parts]
            elapsed = float(overhead[key]["median_ms"])
            pct = float(overhead[key]["median_pct"])
            if not (0 < elapsed and 0 < base and isfinite(pct)
                    and isclose(pct, 100*(elapsed/base-1), abs_tol=1e-6)):
                raise ValueError(f"inconsistent sampling cost for {key}")
            changes[key] = pct
        for group in GROUPS:
            r = pairs[phase, group]
            n, irq = int(r["pairs"]), int(r["nonzero_irq"])
            guest, host = float(r["irq_window_us"])/1000, float(r["host_window_us"])/1000
            if (not 0 <= irq <= n or not 0 < n <= totals[phase, "watch"][2]
                    or not all(isfinite(t) and t > 0 for t in (guest, host))):
                raise ValueError(f"invalid matched windows for {phase}, {group}")
            windows[phase, group] = n, irq, guest, host
        if windows[phase, "gap"][0] != windows[phase, "ordinary"][0]:
            raise ValueError("unequal pair counts")
    return totals, changes, windows


def plot(folder, output):
    if output.suffix.lower() != ".png":
        raise ValueError("expected PNG output")
    times = timing(folder)
    totals, changes, windows = diagnostics(folder)
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16, 10), facecolor="white")

    def label(x, y, s, size=11, color=MUTED, bold=False, align="left"):
        fig.text(x, y, s, fontsize=size, color=color, va="center", ha=align,
                 weight="bold" if bold else "normal")

    def line(x, y, end_x, end_y, color=GRID, width=1):
        fig.add_artist(Line2D([x, end_x], [y, end_y], color=color, lw=width,
                              solid_capstyle="butt", transform=fig.transFigure))

    label(.035, .951, "Heat2D    /    小网格推进耗时与独立计算段突增", 20, INK, True)
    label(.965, .951, "DRNR    ·    每轴 256 个区间    ·    96 步    ·    4 个进程 × 2 个线程",
          11.5, INK, True, "right")
    label(.035, .898, "三种内核保持 direct 通信、每 16 行轮询和原始 CPU 绑定。每批 60 个独立 MPI 作业，每版 240 次无采样推进。", 11.5)
    for y in (.866, .518, .129):
        line(.035, y, .965, y)

    limit = ceil(2*max(q for group in times for m, q in group))/2+.32
    for i, (group, phase) in enumerate(zip(times, ("首轮", "复测"))):
        x = .035+i*.48
        label(x, .820, f"{phase}    /    无采样推进耗时（ms）", 13, INK, True)
        for j, (legend, color, mark) in enumerate((("中位数", BLUE, "o"), ("P90", TEAL, "D"))):
            px = x+.301+j*.088
            fig.add_artist(Line2D([px], [.82], marker=mark, color=color, ms=7,
                                  transform=fig.transFigure))
            label(px+.012, .82, legend, 11, color, True)
        ax = fig.add_axes([x+.09, .636, .36, .146])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=9, colors=MUTED, labelsize=10)
        ax.set(yticks=[0, 1, 2], yticklabels=MODES, xlim=(0, limit), ylim=(2.45, -.45))
        ax.tick_params(axis="y", colors=INK, labelsize=11)
        ax.grid(axis="x", color=GRID, lw=.8)
        ax.set_axisbelow(True)
        for y, (m, q) in enumerate(group):
            ax.hlines(y, m, q, color="#adc6d3", lw=2.8)
            for x0, c, marker, dx, align in ((m, BLUE, "o", -10, "right"),
                                              (q, TEAL, "D", 10, "left")):
                ax.scatter(x0, y, marker=marker, color=c, edgecolor="white", s=85, zorder=3)
                ax.annotate(f"{x0:.3f}", (x0,y), xytext=(dx,0), textcoords="offset points",
                            color=c, ha=align, va="center", size=11.5, weight="bold")
        dm, dq = [b/a-1 for a,b in zip(group[0],group[-1])]
        label(x, .559, f"direct-tuned 相对 direct    中位数 {dm:+.2%}    ·    P90 {dq:+.2%}", 11, INK)

    line(.502, .155, .502, .491)
    label(.035, .474, "原版 direct    /    每 16 步采样一次", 13, INK, True)
    label(.035, .433, "耗时达到同组中位数的 2 倍且增加至少 20 µs，记为突增。周期仅计用户态。", 10.8)
    for x, name in zip((.035, .236, .351, .465), ("样本与分类", "线程采样", "加测中断", "合计")):
        label(x, .384, name, 11, INK, True, "left" if x==.035 else "right")
    line(.035, .361, .465, .361)
    names = ("计算段数", "突增段数", "CPU 时间增、周期增幅不足", "CPU 时间与周期同增", "来宾线程切出", "未定")
    for j, title in enumerate(names):
        y = .337-.032*j
        vals = [sum(totals[phase, level][j] for phase in PHASES) for level in LEVELS]
        color = RUST if j==2 else INK
        label(.035, y, title, 10.4, color, j in (1,2))
        for x, value in zip((.236,.351,.465), (*vals, sum(vals))):
            label(x, y, f"{value:,}", 10.7, color, j in (1,2), "right")
    line(.035, .288, .465, .288)
    label(.531, .474, "加测中断    /    来宾中断计数增加的窗口占比", 13, INK, True)
    label(.531, .433, "在同一作业、时间步和线程内，将周期增幅不足的突增段与计算相同行的普通段配对。", 10.5)
    for i, phase in enumerate(PHASES):
        y = .366-.104*i
        label(.531, y-.019, ("首轮","复测")[i], 11, INK, True)
        for j, group in enumerate(GROUPS):
            c = (RUST,MUTED)[j]
            row_y = y-.038*j
            n, count, *_ = windows[phase,group]
            label(.583, row_y, ("突增段","普通段")[j], 10.8, c, True)
            line(.645, row_y, .86, row_y, "#edf2f6", 10)
            line(.645, row_y, .645+.215*count/n, row_y, c, 10)
            label(.965, row_y, f"{count}/{n}    {count/n:.1%}", 10.5, c, True, "right")

    def span(k):
        values = [row[k] for row in windows.values()]
        return f"{min(values):.2f}～{max(values):.2f} ms"

    label(.531, .166, f"各组窗口中位数    来宾 {span(2)}    ·    宿主 {span(3)}", 10.5)
    cost = [changes[p,"watch"] for p in PHASES]
    label(.035, .089, f"宿主采集保持开启时，原版加测线程与中断，推进中位数相对关闭来宾采样分别变化 {cost[0]:+.2f}% 和 {cost[1]:+.2f}%。准备与清理另计。", 11)
    label(.035, .044, "中断包含硬中断与软中断。毫秒级窗口内的中断或 Hyper-V 调度活动只能提供关联线索，无法确认单次微秒级突增是否由虚拟 CPU 暂停引起。", 11)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        plot(args.source, args.output)
    except (OSError, ValueError, csv.Error, KeyError, RuntimeError) as error:
        parser.error(str(error))
