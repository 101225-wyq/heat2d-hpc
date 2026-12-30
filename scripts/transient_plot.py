"""Plot the iteration controls and measured sweep choices from the archived CSVs."""
import argparse
import shutil
import tempfile
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from direction_report import read
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from transient_run import CASES, CONTROLS, GRIDS, KNOTS

MODES = {"mix": "混合", "smooth": "低频", "x": "单模 X", "y": "单模 Y",
         "tilt-x": "低频 + X", "tilt-y": "低频 + Y"}
BREAK_EVEN = 100*(1-273/289)
NEW_MARGIN = 100*(1-1/1.07306)


def font(directory):
    """Use installed CJK fonts. On WSL allow the Windows system fonts too."""
    for name in ("msyh.ttc", "msyhbd.ttc"):
        path = Path("/mnt/c/Windows/Fonts") / name
        if path.is_file():
            # Stage fonts only for this process. Repeated glyph reads via /mnt/c are slow.
            local = Path(directory) / name
            shutil.copyfile(path, local)
            font_manager.fontManager.addfont(str(local))
    names = {item.name for item in font_manager.fontManager.ttflist}
    for family in ("Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "PingFang SC"):
        if family in names:
            matplotlib.rcParams["font.family"] = [family, "DejaVu Sans"]
            return
    raise RuntimeError("Install Noto Sans CJK SC or make Microsoft YaHei available.")


def key(row):
    n, steps, mode = int(row["n"]), int(row["steps"]), row["mode"]
    if (n not in GRIDS or GRIDS[n] != (row["layout"], int(row["rx"]), int(row["ry"]))
            or steps <= 0 or mode not in MODES or min(int(row[k]) for k in ("ix", "iy")) <= 0):
        raise ValueError(f"unexpected grid, steps, mode or iteration count for {n} {steps} {mode}")
    return n, steps, mode


def load(data):
    counts = {}
    for row in read(data/"controls.csv"):
        index = key(row)
        if index in counts:
            raise ValueError(f"duplicate control for {index}")
        counts[index] = int(row["ix"]), int(row["iy"])
    steps = sorted({s for _, s, _ in counts})
    if counts.keys() != set(CONTROLS):
        raise ValueError("expected a complete two-grid control matrix")

    times = {}
    for row in read(data/"summary.csv"):
        index = key(row)
        pair = int(row["ix"]), int(row["iy"])
        if (index in times or pair != counts.get(index)
                or any(row[k] not in ("X", "Y") for k in ("old", "new"))):
            raise ValueError(f"duplicate or inconsistent result for {index}")
        numbers = ("x_ms", "y_ms", "old_ms", "new_ms", "old_us", "new_us")
        values = {k: float(row[k]) for k in numbers}
        if (any(not isfinite(v) or v <= 0 for v in values.values())
                or any(values[k+"_us"] >= 1000*values[k+"_ms"] for k in ("old", "new"))):
            raise ValueError(f"invalid measured time for {index}")
        times[index] = dict(values, X=pair[0], Y=pair[1], old=row["old"], new=row["new"])
    if times.keys() != set(CASES):
        raise ValueError("expected timed cases for both grids")
    return steps, counts, times


def heading(fig, height, title, subtitle):
    fig.text(.032, 1-.46/height, title, color=INK, fontsize=19, weight="bold")
    fig.text(.968, 1-.45/height, "Heat2D    /    PCG", ha="right", color=BLUE, fontsize=13, weight="bold")
    fig.text(.032, 1-.84/height, subtitle, color=MUTED, fontsize=11.5)


def grid_label(n):
    layout, x, y = GRIDS[n]
    return f"{n} × {n}    {layout}     /     X ×{x}    Y ×{y}"


def controls(steps, counts, path):
    height = 3.6+.59*len(steps)
    fig = plt.figure(figsize=(17, height))
    heading(fig, height, "固定网格下，时间步长和初温如何影响 PCG 收敛",
            "终止时刻为 1/64，步长 Δt = 1/(64 N)。每格上行为迭代节省率（1 − XYX 总迭代 / YXY 总迭代），下行为每步平均迭代次数 XYX / YXY。")
    savings = {k: 100*(1-x/y) for k, (x, y) in counts.items()}
    span = max(1, max(savings.values())-NEW_MARGIN, BREAK_EVEN-min(savings.values()))
    left = LinearSegmentedColormap.from_list("favor_y", ["#f7ded2", RUST])
    right = LinearSegmentedColormap.from_list("favor_x", ["#cce9e6", TEAL])

    def color(pct):
        if pct <= BREAK_EVEN:
            return left((BREAK_EVEN-pct)/span)
        if pct > NEW_MARGIN:
            return right((pct-NEW_MARGIN)/span)
        return matplotlib.colors.to_rgba("#ffe29a")

    for col, n in enumerate(GRIDS):
        ax = fig.add_axes([.032+.48*col, 1.53/height, .456, (height-2.67)/height])
        ax.set_xlim(-.73, len(MODES))
        ax.set_ylim(len(steps), -1.5)
        ax.set_axis_off()
        ax.text(-.73, -1.07, grid_label(n), color=BLUE, fontsize=13, weight="bold")
        ax.text(-.73, -.44, "步数 N", color=MUTED, fontsize=10.8, va="center")
        for j, (mode, name) in enumerate(MODES.items()):
            calibrated = mode in ("smooth", "x", "y")
            ax.text(j+.5, -.44, name, ha="center", va="center", fontsize=10.8,
                    color=BLUE if calibrated else INK, weight="bold" if calibrated else "normal")
        for i, s in enumerate(steps):
            ax.text(-.46, i+.5, s, ha="center", fontsize=11, va="center",
                    color=BLUE if s in KNOTS else INK, weight="bold" if s in KNOTS else "normal")
            for j, mode in enumerate(MODES):
                k = n, s, mode
                ix, iy = counts[k]
                pct = savings[k]
                shade = color(pct)
                light = sum(w*((c+.055)/1.055)**2.4 for w, c in zip((.2126, .7152, .0722), shade))
                ax.add_patch(Rectangle((j, i), 1, 1, fc=shade, ec="white", lw=1.6))
                ax.text(j+.5, i+.33, f"{pct:.2f}%", ha="center", va="center", fontsize=11.8,
                        color="white" if light < .20 else "#102539", weight="bold")
                ax.text(j+.5, i+.73, f"{ix/s:.2f} / {iy/s:.2f}", ha="center", va="center",
                        fontsize=9.4, color="white" if light < .20 else "#192e3d")
    fig.text(.032, 1.05/height, f"旧标定打平点   {BREAK_EVEN:.2f}%     /     新临界门槛   {NEW_MARGIN:.2f}%", color=INK, fontsize=11.5, weight="bold")
    fig.text(.39, 1.05/height, "橙色   均偏向 Y", color=RUST, fontsize=11.5, weight="bold")
    fig.text(.59, 1.05/height, "黄色   旧选 X，新选 Y", color="#996309", fontsize=11.5, weight="bold")
    fig.text(.84, 1.05/height, "绿色   均偏向 X", color=TEAL, fontsize=11.5, weight="bold")
    fig.text(.032, .67/height, "蓝字步数与蓝字初温交叉的 60 格用于标定。颜色由实测迭代数和两条门槛决定。模型依据预测值选向，实测最快方向见耗时对照图。", color=MUTED, fontsize=10.5)
    fig.text(.032, .29/height, "网格数字为每轴区间数。混合为原三模态初温，低频为双轴基模，单模 X、Y 分别只沿对应轴变化。", color=MUTED, fontsize=10.5)
    fig.savefig(path, dpi=136, facecolor="white")
    plt.close(fig)


def comparison(times, path):
    height = 3.3+.38*(len(times)+len(GRIDS))
    fig = plt.figure(figsize=(17, height))
    heading(fig, height, "首扫选择与实际耗时", "旧模型 sweep-geometry    →    新模型 sweep-transient"
            "        /        X 表示 XYX，Y 表示 YXY        /        以固定方向的整次耗时中位数判定命中")
    ax = fig.add_axes([.032, 1.06/height, .936, (height-2.08)/height])
    ax.set_xlim(0, 100)
    ax.set_ylim(len(times)+len(GRIDS)-.5, -2.25)
    ax.set_axis_off()

    def label(x, y, text, color=INK, align="center", bold=False, size=10.5):
        ax.text(x, y, text, color=color, va="center", ha=align,
                weight="bold" if bold else "normal", fontsize=size)

    zero = 86
    for x, title, sub in ((2, "步数", "N"), (7.7, "初温", "模态"),
                          (18.2, "固定耗时 (ms)", "XYX   /   YXY"), (26.2, "较快", "固定法"),
                          (33.1, "首扫决策", "旧  →  新"), (43, "总迭代", "旧  →  新"),
                          (54.5, "选择 (μs)", "旧  →  新"), (67.6, "整次耗时 (ms)", "旧  →  新"),
                          (zero, "相对旧模型节时率", "变慢        |        加快")):
        label(x, -1.73, title, bold=True, size=11)
        label(x, -.99, sub, MUTED, size=9.7)

    def saving(r):
        return 100*(1-r["new_ms"]/r["old_ms"])

    def best(r):
        if r["x_ms"] == r["y_ms"]:
            return "="
        return "X" if r["x_ms"] < r["y_ms"] else "Y"

    scale = 8.2/max(1, max(abs(saving(r)) for r in times.values()))
    y = 0
    for n in GRIDS:
        rows = [(s, mode, r) for (grid, s, mode), r in times.items() if grid == n]
        ax.axhspan(y-.5, y+.5, color="#edf4fa", lw=0)
        hits = [sum(r[k] == best(r) for _, _, r in rows) for k in ("old", "new")]
        label(.5, y, grid_label(n), BLUE, "left", bold=True, size=11)
        label(32, y, f"命中    {hits[0]} / {len(rows)}   →   {hits[1]} / {len(rows)}", BLUE, "left", bold=True)
        y += 1
        ax.vlines(zero, y-.5, y+len(rows)-.5, color=MUTED, lw=.8)
        for s, mode, row in sorted(rows, key=lambda r: (r[0], list(MODES).index(r[1]))):
            label(2, y, s)
            label(7.7, y, MODES[mode])
            label(17.45, y, f'{row["x_ms"]:.2f}', align="right")
            label(18.2, y, "/", MUTED)
            label(18.95, y, f'{row["y_ms"]:.2f}', align="left")
            winner = best(row)
            label(26.2, y, winner, BLUE, bold=True)
            old, new = row["old"], row["new"]
            for x, choice in ((31.35, old), (34.85, new)):
                label(x, y, choice, TEAL if choice == winner else RUST, bold=True)
            label(33.1, y, "→", MUTED)
            for x, before, after in ((43, row[old], row[new]),
                                     (54.5, f'{row["old_us"]:.2f}', f'{row["new_us"]:.2f}'),
                                     (67.6, f'{row["old_ms"]:.2f}', f'{row["new_ms"]:.2f}')):
                label(x-1.3, y, before, MUTED, "right")
                label(x, y, "→", MUTED)
                label(x+1.3, y, after, INK, "left")
            gain = saving(row)
            color = TEAL if gain > 0 else RUST if gain < 0 else MUTED
            ax.barh(y, scale*gain, left=zero, color=color, height=.36)
            label(100, y, f"{gain:+.2f}%" if abs(gain) >= .005 else "≈ 0%", color, "right", bold=True)
            ax.axhline(y+.5, color=GRID, lw=.6)
            y += 1
    fig.text(.032, .64/height, "首扫决策一列中，绿色表示选中较快的固定方向，橙色表示未命中。判断时使用未舍入的中位数。", color=MUTED, fontsize=10.7)
    fig.text(.032, .27/height, "选择开销已包含在整次耗时中。节时率 = 1 − 新模型整次中位数 / 旧模型整次中位数。小幅差异可能受计时波动影响。", color=MUTED, fontsize=10.7)
    fig.savefig(path, dpi=136, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    steps, counts, times = load(args.data)
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as directory:
        font(directory)
        controls(steps, counts, args.out/"controls.png")
        comparison(times, args.out/"comparison.png")
