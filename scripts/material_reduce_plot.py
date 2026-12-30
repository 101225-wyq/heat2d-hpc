"""Compare MPI policy speedups with separate per-process phase diagnostics."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from material_reduce_report import summarize
from material_reduce_run import LAYOUTS, POLICIES, SIZES
from transient_plot import font

NAMES = {"base": "原始", "batch": "分批归约", "compact": "紧凑系数", "both": "两项组合"}
FACES = {"aligned": "水平重合", "crossing": "竖直穿过"}
PHASES = (("reduce_ms", "全局归约", BLUE), ("halo_ms", "相邻行交换", RUST),
          ("checkpoint_ms", "快照复制", "#77539b"))


def load(data):
    if (data/"samples.csv").is_file():
        for name, table in summarize(data).items():
            if (data/(name+".csv")).read_bytes() != table.encode():
                raise ValueError(f"archived {name} differs from the raw MPI samples")
    values = {}
    with (data/"summary.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = int(row["n"]), row["layout"], row["policy"]
            fields = ("median_ms", "p90_ms", "speedup", *(k for k, _, _ in PHASES))
            v = {k: float(row[k]) for k in fields}
            if (key in values or not all(isfinite(x) and x >= 0 for x in v.values())
                    or not 0 < v["median_ms"] <= v["p90_ms"] or not v["speedup"]
                    or not v["reduce_ms"] or not v["halo_ms"]
                    or (v["checkpoint_ms"] > 0) != (key[2] in ("batch", "both"))):
                raise ValueError(f"invalid or duplicate policy data for {key}")
            values[key] = v
    if set(values) != {(n, m, p) for n in SIZES for m in LAYOUTS for p in POLICIES}:
        raise ValueError("incomplete MPI comparison")
    for (n, m, p), v in values.items():
        ratio = values[n, m, "base"]["median_ms"]/v["median_ms"]
        if not isclose(ratio, v["speedup"], rel_tol=1e-8):
            raise ValueError(f"inconsistent speedup for {n} {m} {p}")
    return values


def draw(values, output):
    fig = plt.figure(figsize=(17, 11.5), facecolor="white")

    def text(x, y, s, color=INK, size=11.5, bold=False, ha="left"):
        fig.text(x, y, s, color=color, fontsize=size, weight="bold" if bold else "normal",
                 ha=ha, va="center")

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, transform=fig.transFigure, color=color, lw=0))

    text(.026, .961, "多材料 MPI 求解的加速与同步开销", size=21, bold=True)
    text(.975, .960, "Heat2D    /    4 进程    ·    48 步    ·    12 个配对区组", BLUE, 12.5, True, "right")
    text(.026, .918, "分批归约每 8 步核验一次失败标志并保留批首温度快照。紧凑系数将内部节点的计算系数压缩为 5 个数。"
         "两项组合同时采用这两种优化。", MUTED, 12)
    box(.025, .853, .497, .041, "#eaf3fa")
    box(.532, .853, .443, .041, "#eff5f4")
    text(.035, .874, "正式计时    /    整次求解", BLUE, 13, True)
    text(.541, .874, "独立诊断    /    每进程累计耗时中位数  (ms)", TEAL, 13, True)

    text(.033, .832, "网格与界面", MUTED)
    text(.120, .832, "MPI 策略", MUTED)
    text(.250, .832, "中位数 (ms)", MUTED, ha="right")
    text(.322, .832, "P90 (ms)", MUTED, ha="right")
    speed_left, speed_width = .342, .119
    speed_max = 1.04*max(v["speedup"] for v in values.values())
    text(speed_left, .832, "相对原始策略的加速比", MUTED)
    for j, (_, label, color) in enumerate(PHASES):
        text(.542+j*.148, .832, label, color, 11.5, True)

    top, height = .812, .115
    for i, n in enumerate(SIZES):
        # The diagnostic scale is shared across layouts and phases at each resolution.
        high = max(v[k] for key, v in values.items() if key[0] == n for k, _, _ in PHASES)
        for a, m in enumerate(LAYOUTS):
            y0 = top-(2*i+a)*height
            if a:
                box(.025, y0-height, .950, height, "#f5f8fb")
            box(.025, y0-.0005, .950, .001, GRID)
            box(.105, y0-height+.009, .0008, height-.018, GRID)
            text(.065, y0-.042, f"{n} × {n}", BLUE, 12, True, "center")
            text(.065, y0-.073, FACES[m], MUTED, 11, False, "center")
            for j, p in enumerate(POLICIES):
                v = values[n, m, p]
                speed = v["speedup"]
                color = MUTED if abs(speed-1) < .005 else TEAL if speed > 1 else RUST
                y = y0-height*(j+.5)/4
                text(.120, y, NAMES[p], INK, 11)
                digits = 3 if n == 64 else 2
                text(.250, y, f'{v["median_ms"]:.{digits}f}', INK, 11, False, "right")
                text(.322, y, f'{v["p90_ms"]:.{digits}f}', MUTED, 11, False, "right")
                box(speed_left, y-.005, speed_width*speed/speed_max, .010, color)
                text(.514, y, f"{speed:.2f}×", color, 11.3, True, "right")
                for t, (field, _, tint) in enumerate(PHASES):
                    x = .542+t*.148
                    value = v[field]
                    if value > 0:
                        box(x, y-.005, .080*value/high, .010, tint)
                    label = f"{value:.3f}" if value < 1 else f"{value:.2f}"
                    text(x+.130, y, label if value else "—", tint if value else MUTED,
                         11, False, "right")
    y_end = top-6*height
    x = speed_left+speed_width/speed_max
    fig.add_artist(plt.Line2D([x, x], [y_end, top], transform=fig.transFigure, color=INK,
                              lw=1.05, ls=(0, (3, 3))))
    box(.025, y_end, .950, .001, GRID)
    text(.026, .091, "水平界面与中间切口重合，竖直界面穿过三个切口。加速比为同一网格与布局的原始 MPI 中位耗时除以当前中位耗时。"
         "虚线为 1 倍，绿色提速，橙色退步，灰色与原始相差不足 0.5%。", MUTED, 10.7)
    text(.026, .057, "右侧各项先在每轮对 4 个进程取平均，再跨轮取中位数。同一网格的三项和两种布局共用长度刻度，不同网格分别缩放。"
         "横线表示无快照。", MUTED, 10.7)
    text(.026, .025, "全局归约和行交换均含进程到达差引起的等待。分项来自独立诊断，不能相加还原左侧整次求解耗时。", MUTED, 10.7)
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    values = load(args.data)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temp:
        font(temp)
        draw(values, args.out)
