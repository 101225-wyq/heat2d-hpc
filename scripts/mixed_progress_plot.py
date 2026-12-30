"""Compare MPI_Test intervals with the same-layout, unpolled overlap baseline."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

CASES = tuple(product((256, 1024), ("DRNR", "RNDR")))
INTERVALS = (1, 4, 16, 64)
MODES = ("blocking", "overlap", *(f"poll{k}" for k in INTERVALS))
TIMES = ("median_ms", "p90_ms", "mpi_ms")
METRICS = (*TIMES, "wait_ms", "test_ms", "calls", "done_pct")
TITLES = ("推进耗时中位数", "推进耗时 P90", "MPI 调用耗时中位数", "检测到的完成比例")
CHANGE = LinearSegmentedColormap.from_list("change", (TEAL, "#f4f7f9", RUST), 257)
DONE = LinearSegmentedColormap.from_list("done", ("#eaf4fc", BLUE))


CHECK_ROWS = {256: 16, 1024: 1}


def read(source, validation=False):
    data, blocks = {}, set()
    with source.open(newline="") as f:
        reader = csv.DictReader(f, strict=True)
        if not {"N", "layout", "mode", "blocks", *METRICS}.issubset(reader.fieldnames or ()):
            raise ValueError("missing progress scan columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"bad column count on line {reader.line_num}")
            case, mode = (int(row["N"]), row["layout"]), row["mode"]
            v = {key: float(row[key]) for key in METRICS}
            no_test = mode in ("blocking", "overlap") or (case[0] == 256 and mode == "poll64")
            if ((case, mode) in data or not all(isfinite(x) and x >= 0 for x in v.values())
                    or not 0 < v["median_ms"] <= v["p90_ms"] or not v["mpi_ms"]
                    or v["done_pct"] > 100 or int(row["blocks"]) <= 0
                    or (v["calls"] == 0) != no_test
                    or (no_test and (v["done_pct"] or v["test_ms"]))
                    or any(k in row and int(row[k]) != count
                           for k, count in (("steps", 96), ("ranks", 4), ("threads", 2)))):
                raise ValueError(f"invalid or duplicate scan row for {case}, {mode}")
            blocks.add(int(row["blocks"]))
            data[case, mode] = v
    if validation:
        expected = {(case, mode) for case in CASES
                    for mode in ("blocking", "overlap", f"poll{CHECK_ROWS[case[0]]}")}
        if set(data) != expected or blocks != {36}:
            raise ValueError("expected four cases with blocking, overlap and selected interval, 36 blocks")
    elif set(data) != set(product(CASES, MODES)) or len(blocks) != 1:
        raise ValueError("expected four cases, six methods and equal block counts")
    return data, blocks.pop()


def percent(value):
    if value == 0:
        return "0%"
    if abs(value) < .05:
        return ("升" if value > 0 else "降") + "<0.1%"
    return f"{value:+.1f}%".replace("-", "−")


def plot(source, output):
    if source.resolve() == output.resolve():
        raise ValueError("output would overwrite the timing summary")
    data, blocks = read(source)
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(17, 8.7), facecolor="white")

    def text(x, y, label, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, label, fontsize=size, color=color, weight="bold" if bold else "normal",
                 ha=align, va="center")

    def rule(y):
        fig.add_artist(Line2D([.03, .97], [y, y], color=GRID, lw=1, transform=fig.transFigure))

    text(.03, .943, "Heat2D    /    分段调用 MPI_Test 对混合边界求解的影响", 21, bold=True)
    text(.97, .943, "4 个 MPI 进程 × 每进程 2 个 OpenMP 线程", 13, align="right")
    text(.03, .88, f"固定 8 核    ·    96 步    ·    每种配置 {blocks} 个区组    ·    "
         "列号表示主线程每计算多少行就检查一次尚未完成的请求", 12, MUTED)
    rule(.844)
    text(.03, .794, "相对未轮询的 overlap 版本", 12, bold=True)
    for x, label, color in ((.246, "耗时下降", TEAL), (.358, "耗时上升", RUST)):
        fig.add_artist(Rectangle((x, .782), .014, .024, color=color, transform=fig.transFigure))
        text(x+.021, .794, label, 11.5, color, True)
    text(.472, .794, "前三图越低越好，颜色在 ±30% 处饱和", 11, MUTED)
    text(.97, .794, "右图为请求完成比例，色阶 0 至 100%", 11, BLUE, True, "right")

    top, height = .63, .093
    text(.03, .674, "每轴区间", 11, MUTED)
    text(.111, .674, "边界", 11, MUTED, align="center")
    for i, (n, label) in enumerate(CASES):
        y = top - height*(i+.5)
        if i % 2 == 0:
            text(.03, y-height/2, str(n), 16, bold=True)
        text(.111, y, label, 12, align="center")
    for j, left in enumerate((.151, .36, .569, .778)):
        text(left, .733, TITLES[j], 13.5, BLUE if j == 3 else INK, True)
        text(left+.192, .733, "常规运行" if j < 2 else "独立诊断", 10, MUTED, align="right")
        width = .192/4
        for x, k in enumerate(INTERVALS):
            xc = left + width*(x+.5)
            text(xc, .674, f"{k} 行", 11.5, align="center")
            for i, case in enumerate(CASES):
                row, base = data[case, f"poll{k}"], data[case, "overlap"]
                if j == 3:
                    value = row["done_pct"]
                    label = f"{value:.1f}%" if row["calls"] else "无轮询"
                    color = DONE(value/100)
                else:
                    value = 100*(row[TIMES[j]]/base[TIMES[j]]-1)
                    label, color = percent(value), CHANGE(.5+value/60)
                if not row["calls"]:
                    color = (.92, .93, .94, 1)
                lum = sum(c**2.2*w for c, w in zip(color, (.2126, .7152, .0722)))
                fg = "white" if lum < .2 else INK
                yc = top - height*(i+.5)
                fig.add_artist(Rectangle((xc-width/2, yc-height/2), width, height,
                                         facecolor=color, edgecolor="white", lw=2,
                                         transform=fig.transFigure))
                text(xc, yc, label, 11 if len(label) > 7 else 11.8, fg, True, "center")
    rule(top-2*height)
    rule(.218)
    text(.03, .171, "灰格为 256 区间、间隔 64 行的对照。主线程的独立行不足 64 行，"
         "实际没有调用 MPI_Test。前三图保留该次计时与基线的差异。", 11, MUTED)
    text(.03, .113, "前三图按同一网格与边界下各自统计量之比计算变化。MPI 耗时取各进程投递、"
         "MPI_Test 与 Waitall 累计用时的最大值，再跨区组取中位数。", 11, MUTED)
    text(.03, .055, "完成比例统计在 Waitall 前由 MPI_Test 检测到已完成的邻居请求，"
         "不含空邻居。右两图来自独立诊断，不能据此推算净加速。", 11, MUTED)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=140)
    plt.close(fig)


def compare(source, repeat, output):
    """Display each independent batch against its own unpolled baseline."""
    if len({p.resolve() for p in (source, repeat, output)}) != 3:
        raise ValueError("need two distinct summaries and a separate output file")
    batches = [read(p, validation=True)[0] for p in (source, repeat)]
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16.5, 8.7), facecolor="white")

    def text(x, y, label, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, label, fontsize=size, color=color, weight="bold" if bold else "normal",
                 ha=align, va="center")

    def rule(y):
        fig.add_artist(Line2D([.03, .97], [y, y], color=GRID, lw=1, transform=fig.transFigure))

    text(.03, .943, "Heat2D    /    MPI_Test 分段轮询的两批独立验证", 21, bold=True)
    text(.97, .943, "4 个 MPI 进程 × 每进程 2 个 OpenMP 线程", 13, align="right")
    text(.03, .88, "固定 8 核    ·    96 步    ·    每批 36 个独立区组    ·    "
         "每个百分比均以本批同一算例的未轮询 overlap 版本为基线", 12, MUTED)
    rule(.844)
    text(.03, .794, "轮询版相对耗时变化", 12, bold=True)
    for x, label, color in ((.215, "耗时下降", TEAL), (.335, "耗时上升", RUST)):
        fig.add_artist(Rectangle((x, .782), .014, .024, color=color, transform=fig.transFigure))
        text(x+.021, .794, label, 11.5, color, True)
    text(.97, .794, "各图采用同一色阶，越低越好，颜色在 ±30% 处饱和", 11, MUTED, align="right")
    top, height = .63, .093
    for x, title in ((.065, "每轴区间"), (.151, "轮询间隔"), (.24, "边界")):
        text(x, .674, title, 11, MUTED, align="center")
    for i, (n, layout) in enumerate(CASES):
        y = top - height*(i+.5)
        if i % 2 == 0:
            text(.065, y-height/2, str(n), 16, bold=True, align="center")
            text(.151, y-height/2, f"{CHECK_ROWS[n]} 行", 14, bold=True, align="center")
        text(.24, y, layout, 12, align="center")
    for j, left in enumerate((.286, .52, .754)):
        text(left, .733, TITLES[j], 14, bold=True)
        text(left+.216, .733, "常规运行" if j < 2 else "独立诊断", 10, MUTED, align="right")
        for col, batch in enumerate(batches):
            xc = left+.108*(col+.5)
            text(xc, .674, ("首轮验证", "位置均衡复测")[col], 11.5, align="center")
            for i, case in enumerate(CASES):
                mode = f"poll{CHECK_ROWS[case[0]]}"
                value = 100*(batch[case, mode][TIMES[j]]/batch[case, "overlap"][TIMES[j]]-1)
                color = CHANGE(.5+value/60)
                lum = sum(c**2.2*w for c, w in zip(color, (.2126, .7152, .0722)))
                yc = top-height*(i+.5)
                fig.add_artist(Rectangle((xc-.054, yc-height/2), .108, height,
                                         facecolor=color, edgecolor="white", lw=2,
                                         transform=fig.transFigure))
                text(xc, yc, percent(value), 14, "white" if lum < .2 else INK, True, "center")
    rule(top-2*height)
    rule(.218)
    text(.03, .171, "两批均平衡了三种通信模式的运行顺序。首轮验证中，每个算例在四个位置各出现 8 至 10 次，"
         "位置均衡复测中各出现 9 次。", 11, MUTED)
    text(.03, .113, "耗时变化按各自统计量之比计算。MPI 耗时取各进程投递、MPI_Test 与 Waitall 累计用时的最大值，"
         "再跨区组取中位数。", 11, MUTED)
    text(.03, .055, "轮询间隔表示主线程每计算多少行就检查一次未完成的请求。仅凭两批结果的差异，"
         "无法确定算例位置对性能的影响。", 11, MUTED)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeat", type=Path, help="position-balanced validation summary")
    args = parser.parse_args()
    try:
        if args.repeat:
            compare(args.summary, args.repeat, args.output)
        else:
            plot(args.summary, args.output)
    except (OSError, csv.Error, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
