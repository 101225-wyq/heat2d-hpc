"""Show whole-run timings separately from the end ranks' horizontal wall costs."""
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
from material_wall_report import summarize
from material_wall_run import ARMS, LAYOUTS, SIZES
from transient_plot import font

CASES = [(n, m) for n in SIZES for m in LAYOUTS]
FACES = {"aligned": "水平重合", "crossing": "竖直穿过"}
FOUR = (("four-compact", "紧凑内点", BLUE),
        ("four-wall", "优化端行", "#487ebb"),
        ("four-reuse", "复用系数", "#76549f"),
        ("four-wall-reuse", "两项组合", TEAL))


def load(data):
    for name, content in summarize(data).items():
        if (data/(name+".csv")).read_bytes() != content.encode():
            raise ValueError(f"raw MPI measurements differ from {name}.csv")
    values = {}
    with (data/"summary.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = int(row["n"]), row["layout"], row["arm"]
            v = {k: float(row[k]) for k in ("median_ms", "p90_ms", "boundary_us", "effect_pct")}
            if (key in values or not all(map(isfinite, v.values()))
                    or not 0 < v["median_ms"] <= v["p90_ms"] or v["boundary_us"] <= 0):
                raise ValueError(f"invalid or duplicate timing for {key}")
            values[key] = v
    if set(values) != {(n, m, arm) for n, m in CASES for arm in ARMS}:
        raise ValueError("incomplete wall data")
    for (n, layout, arm), v in values.items():
        base = arm.split("-")[0]+"-compact"
        effect = 100*(1-v["median_ms"]/values[n, layout, base]["median_ms"])
        if not isclose(effect, v["effect_pct"], abs_tol=1e-6):
            raise ValueError(f"mismatched saving for {n} {layout} {arm}")
    return values


def draw(values, output):
    fig = plt.figure(figsize=(17, 11.5), facecolor="white")

    def text(x, y, label, color=INK, size=11.4, bold=False, ha="left"):
        fig.text(x, y, label, color=color, fontsize=size, weight="bold" if bold else "normal",
                 ha=ha, va="center")

    def rect(x, y, width, height, color):
        fig.add_artist(Rectangle((x, y), width, height, transform=fig.transFigure, color=color, lw=0))

    def saving(x, y, value):
        label = f"{value:+.1f}%" if abs(value) >= .05 else "0.0%"
        tint = MUTED if abs(value) < .05 else TEAL if value > 0 else RUST
        text(x, y, label, tint, 11.3, True, "right")

    text(.026, .959, "多材料 MPI 求解中的边界行优化与系数复用", size=21, bold=True)
    text(.975, .959, "Heat2D    /    4 进程    ·    每轮 48 步    ·    12 个配对区组", BLUE, 12, True, "right")
    text(.026, .915, "四种策略都使用紧凑内点。左侧分四次续算，检验重复装配的成本。右侧只调用一次，观察首末进程的物理边界行。", MUTED, 12)
    rect(.025, .851, .572, .042, "#eaf3fa")
    rect(.606, .851, .369, .042, "#e9f5f3")
    text(.036, .872, "4 × 12 步    /    端到端耗时", BLUE, 13, True)
    text(.619, .872, "1 × 48 步    /    首末物理行累计耗时", TEAL, 13, True)
    text(.034, .829, "网格与界面", MUTED)
    text(.118, .829, "策略", MUTED)
    text(.191, .829, "实条为中位数，竖线为 P90", MUTED, 11)
    text(.466, .829, "中位数 (ms)", MUTED, 11, ha="right")
    text(.526, .829, "P90 (ms)", MUTED, 11, ha="right")
    text(.587, .829, "节省", MUTED, 11, ha="right")
    text(.619, .829, "端行计算", MUTED)
    text(.689, .829, "独立诊断轮", MUTED)
    text(.960, .829, "中位数 (μs)", MUTED, ha="right")

    top, height = .807, .114
    for index, (n, layout) in enumerate(CASES):
        start = top-index*height
        if index % 2:
            rect(.025, start-height, .950, height, "#f6f8fa")
        rect(.025, start-.0006, .950, .001, GRID)
        rect(.107, start-height+.007, .00075, height-.014, GRID)
        rect(.601, start-height+.007, .00075, height-.014, GRID)
        text(.066, start-.042, f"{n} × {n}", BLUE, 12, True, "center")
        text(.066, start-.073, FACES[layout], MUTED, 11, False, "center")
        group = {arm: values[n, layout, arm] for arm in ARMS}
        digits = 3 if n == 64 else 2
        # Compare both layouts on the same scale within each resolution.
        high = max(values[n, side, key]["p90_ms"] for side in LAYOUTS for key, _, _ in FOUR)
        for j, (key, label, tint) in enumerate(FOUR):
            y = start-height*(j+.5)/4
            v = group[key]
            text(.118, y, label, INK, 11)
            rect(.191, y-.0054, .190*v["p90_ms"]/high, .0108, "#dce5ee")
            rect(.191, y-.0054, .190*v["median_ms"]/high, .0108, tint)
            rect(.191+.190*v["p90_ms"]/high-.00065, y-.008, .0013, .016, INK)
            text(.466, y, f'{v["median_ms"]:.{digits}f}', INK, 11, False, "right")
            text(.526, y, f'{v["p90_ms"]:.{digits}f}', MUTED, 11, False, "right")
            if j:
                saving(.587, y, v["effect_pct"])
            else:
                text(.587, y, "基准", MUTED, 10.6, False, "right")

        high = max(values[n, side, arm]["boundary_us"] for side in LAYOUTS
                   for arm in ("one-compact", "one-wall"))
        for j, (key, label, tint) in enumerate((("one-compact", "优化前", BLUE), ("one-wall", "优化后", TEAL))):
            y = start-.021-j*.030
            value = group[key]["boundary_us"]
            text(.619, y, label, tint, 11)
            rect(.689, y-.006, .193*value/high, .012, tint)
            text(.960, y, f"{value:.2f}", tint, 11.3, True, "right")
        before, after = (group[arm]["median_ms"] for arm in ("one-compact", "one-wall"))
        text(.619, start-.087, f"整次中位数    {before:.{digits}f}  →  {after:.{digits}f}  ms", MUTED, 10.8)
        saving(.960, start-.087, group["one-wall"]["effect_pct"])

    rect(.025, top-len(CASES)*height, .950, .001, GRID)
    text(.026, .093, "百分比按同一网格、界面与调用次数计算整次耗时中位数的节省比例。正值为提速，负值为退步。每栏在同一网格下共用横向刻度。", MUTED, 10.8)
    text(.026, .060, "右栏端行耗时来自独立诊断，每轮先将首末两个进程各自的端行累计耗时取平均，再取 12 轮中位数。整次耗时取正式计时轮的最慢进程。", MUTED, 10.8)
    text(.026, .027, "水平界面与中间分区切口重合，竖直界面穿过三个切口。复用策略在首次调用时装配，后续三次使用相同的网格、物性、边界与步长。", MUTED, 10.8)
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
