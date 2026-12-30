"""Compare explicit immutable MPI operators with the value-checked wall cache."""
import argparse
from math import ceil, isclose, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from direction_report import read
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from material_operator_report import summarize
from transient_plot import font

SIZES = (64, 256, 1024)
FACES = {"aligned": "水平重合", "crossing": "竖直穿过"}
SEGMENTS = {"four": "4 × 12", "sixteen": "16 × 3"}
CASES = [(n, side, count) for n in SIZES for side in FACES for count in SEGMENTS]


def load(data):
    for name, content in summarize(data).items():
        if (data/(name+".csv")).read_bytes() != content.encode():
            raise ValueError(f"raw MPI measurements differ from {name}.csv")
    values = {}
    for row in read(data/"summary.csv"):
        count, method = row["arm"].split("-")
        key = int(row["n"]), row["layout"], count, method
        v = {k: float(row[k]) for k in ("median_ms", "p90_ms", "later_ms", "compare_us", "effect_pct", "wins")}
        if (key in values or not all(map(isfinite, v.values()))
                or not 0 < v["median_ms"] <= v["p90_ms"] or v["later_ms"] <= 0
                or v["compare_us"] < 0 or (v["compare_us"] == 0) != (method == "operator")
                or not v["wins"].is_integer() or not 0 <= v["wins"] <= 12):
            raise ValueError(f"invalid timing for {key}")
        values[key] = v
    if set(values) != {(*case, method) for case in CASES for method in ("reuse", "operator")}:
        raise ValueError("incomplete operator data")
    for case in CASES:
        base, op = (values[case+(method,)] for method in ("reuse", "operator"))
        if not isclose(100*(1-op["median_ms"]/base["median_ms"]), op["effect_pct"], abs_tol=1e-6):
            raise ValueError(f"unexpected median saving for {case}")
    return values


def draw(values, output):
    fig = plt.figure(figsize=(17, 9.4), facecolor="white")

    def text(x, y, label, color=INK, size=11.5, bold=False, ha="center"):
        fig.text(x, y, label, color=color, fontsize=size, weight="bold" if bold else "normal",
                 ha=ha, va="center")

    def rect(x, y, width, height, color):
        fig.add_artist(Rectangle((x, y), width, height, transform=fig.transFigure, color=color, lw=0))

    text(.026, .953, "固定物性下的 MPI 续算成本", size=21, bold=True, ha="left")
    text(.975, .953, "Heat2D    /    4 进程    ·    48 步    ·    每组 12 轮配对", BLUE, 12, True, "right")
    text(.026, .900, "两种方案都只装配一次，使用相同的紧凑内点和物理端行。后续调用时，原方案逐值比对物性数组，不可变算子直接使用已装配的系数。",
         MUTED, 12, ha="left")
    for left, right, label, color, bg in (
            (.025, .202, "网格与分段", INK, "#edf1f6"),
            (.206, .328, "逐值比对  (ms)", BLUE, "#eaf3fa"),
            (.332, .454, "不可变算子  (ms)", TEAL, "#e9f5f3"),
            (.458, .700, "整次中位耗时降幅", INK, "#edf1f6"),
            (.704, .861, "后续每次调用  (ms)", INK, "#edf1f6"),
            (.865, .975, "物性比对  (μs)", BLUE, "#eaf3fa")):
        rect(left, .817, right-left, .052, bg)
        text((left+right)/2, .843, label, color, 12.2, True)
    for x, label in ((.055, "节点数"), (.113, "界面"), (.172, "段数 × 步数"), (.521, "退步   ｜   提速"),
                     (.670, "更快轮数"), (.920, "原方案  rank 0")):
        text(x, .789, label, MUTED, 10.6)
    for x, label in ((.265, "中位数"), (.322, "P90"), (.391, "中位数"), (.448, "P90"),
                     (.633, "降幅"), (.774, "逐值比对"), (.852, "不可变算子")):
        text(x, .789, label, MUTED, 10.6, ha="right")

    top, height = .761, .050
    extent = max(abs(values[case+("operator",)]["effect_pct"]) for case in CASES)
    scale = max(5, ceil(extent/5)*5)
    for i, case in enumerate(CASES):
        n, side, count = case
        base, op = (values[case+(method,)] for method in ("reuse", "operator"))
        y = top-(i+.5)*height
        if i % 4 == 0:
            text(.055, y-1.5*height, f"{n} × {n}", BLUE, 11.6, True)
            rect(.025, y+height/2, .950, .0013, GRID)
        if i % 2 == 0:
            if i % 4 == 2:
                rect(.086, y-1.5*height, .889, 2*height, "#f6f8fa")
            text(.113, y-height/2, FACES[side], MUTED, 11)
        text(.172, y, SEGMENTS[count], INK, 11.4)
        for x, sample, color in ((.265, base, BLUE), (.391, op, TEAL)):
            places = 3 if n == 64 else 2
            text(x, y, f'{sample["median_ms"]:.{places}f}', color, 11.8, True, "right")
            text(x+.057, y, f'{sample["p90_ms"]:.{places}f}', MUTED, 11.3, False, "right")

        effect = op["effect_pct"]
        tint = MUTED if abs(effect) < .05 else TEAL if effect > 0 else RUST
        length = .054*effect/scale
        rect(.521+min(length, 0), y-.008, abs(length), .016, tint)
        rect(.5205, y-height/2, .001, height, "#8fa2b2")
        label = f"{effect:+.1f}%" if abs(effect) >= .05 else "0.0%"
        text(.633, y, label, tint, 11.7, True, "right")
        text(.670, y, f'{int(op["wins"])}/12', INK, 11.4)
        for x, sample, color in ((.774, base, BLUE), (.852, op, TEAL)):
            text(x, y, f'{sample["later_ms"]:.3f}', color, 11.4, False, "right")
        text(.946, y, f'{base["compare_us"]:.2f}', BLUE, 11.4, False, "right")

    bottom = top-len(CASES)*height
    rect(.025, bottom, .950, .0013, GRID)
    for x in (.086, .204, .330, .456, .702, .863):
        rect(x, bottom, .0007, top-bottom, GRID)
    text(.026, .118, f"条形共用 ±{scale}% 刻度。降幅按相同分段下两种方案的整次中位耗时计算。更快轮数统计不可变算子在配对中耗时更短的次数。",
         MUTED, 10.9, ha="left")
    text(.026, .079, "整次耗时含首次装配、温度分发与收集、推进和释放。后续调用按各次最慢进程计时，每轮先对首段之后的各段取均值，再取跨轮中位数。",
         MUTED, 10.9, ha="left")
    text(.026, .040, "最右栏来自独立诊断轮，记录原方案在首段之后每次调用的物性数组比对时间。不可变算子跳过这项操作。水平界面与中间切口重合，竖直界面穿过所有切口。",
         MUTED, 10.9, ha="left")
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
