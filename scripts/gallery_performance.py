"""Use separate, matched baselines for thread placement, scaling and serial kernels."""
import csv
from collections import defaultdict
from statistics import median
from math import isfinite

import hybrid
import unified_report
from gallery_style import BLUE, DATA, MUTED, RUST, TEAL, page, panel, require, save

HOST = "Ryzen 9 8945HX   /   WSL2   /   GCC 13.3   /   "


def parallel(out):
    # Never pool samples across opposite launch orders.
    results = hybrid.summarize(DATA/"hybrid/raw.csv")
    runs = {(n, kind, p, t, order): ms for order, n, steps, kind, p, t, ms, *_ in results}
    fig = page("Parallel layouts on eight cores",
               HOST+"Open MPI 4.1.6   /   Five runs per order   /   Median time to advance",
               "SINGLE HOST",
               "Only the two middle layouts use multiple ranks and multiple threads per rank. The serial reference uses one core.")
    order = [("omp", 1, 8), ("hybrid", 2, 4), ("hybrid", 4, 2), ("mpi", 8, 1)]
    for idx, (n, steps) in enumerate(hybrid.WORK):
        left = .164 + idx*.42
        ax = fig.add_axes([left, .231, .354, .409])
        ax.set_yticks(range(4), ["OpenMP  1 × 8", "Hybrid  2 × 4", "Hybrid  4 × 2",
                                 "MPI  8 × 1"] if idx == 0 else [""]*4)
        serial = []
        for batch, delta, color in (("forward", -.16, TEAL), ("reverse", .16, BLUE)):
            serial.append(runs[n, "serial", 1, 1, batch])
            for y, key in enumerate(order):
                ms = runs[(n, *key, batch)]
                ax.barh(y+delta, ms, .265, color=color, label=batch.capitalize() if y == 0 else None)
                ax.text(ms+1.1, y+delta, f"{ms:.2f}", color=color, fontsize=10.2, va="center")
        ax.set(ylim=(3.55, -.55), xlim=(0, 94), xticks=range(0, 81, 20),
               xlabel="Parallel time (ms)")
        ax.grid(axis="x", lw=.7)
        fig.text(left, .75, f"{n}² interior points  ·  {steps} steps", weight="bold", fontsize=12)
        fig.text(left, .687, f"Serial   {serial[0]:.2f} / {serial[1]:.2f} ms", color=MUTED,
                 fontsize=10.6)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower left", ncol=2,
               bbox_to_anchor=(.042, .095), fontsize=9.8, borderpad=.34)
    fig.text(.459, .115, "Layout = MPI ranks × threads per rank", fontsize=10, color=MUTED)
    save(fig, out, "parallel")


def scaling(out):
    raw, _ = unified_report.summarize(DATA/"unified")
    rows = {(r["n"], r["variant"], r["p"]): r for r in raw}
    fig = page("Strong scaling with vectorized kernels",
               HOST+"Open MPI 4.1.6   /   Five runs   /   Median times   /   One worker per core",
               "SINGLE HOST",
               "Speedup uses the blocked AVX2 serial kernel at the same size. Efficiency = speedup / workers. Each column fixes the work.")
    series = [("omp_simd_local", "OpenMP", TEAL, "o"), ("mpi_simd", "MPI", RUST, "s")]
    for col, (n, steps) in enumerate(((1024, 192), (2048, 48), (3072, 24))):
        left = .096 + col*.302
        fig.text(left, .757, f"{n}² interior  ·  {steps} steps", weight="bold", fontsize=11.6)
        for index, (metric, upper, ticks, label) in enumerate([
                ("speedup", 8.2, [0, 2, 4, 6, 8], "Speedup (×)"),
                ("efficiency", 120, [0, 50, 100], "Efficiency (%)")]):
            ax = fig.add_axes([left, .493-.295*index, .245, .220])
            ax.grid(axis="y", lw=.7)
            if not col:
                ax.set_ylabel(label)
            ax.set(xlim=(-.18, 4.18), ylim=(0, upper), yticks=ticks)
            ax.set_xticks(range(5), ["1", "2", "4", "8", "16"] if index else [""]*5)
            ax.axhline(100 if index else 1, color=MUTED, ls="--", lw=1)
            for variant, name, color, symbol in series:
                points = [rows[n, variant, p] for p in (1, 2, 4, 8, 16)]
                require(all(r["steps"] == steps for r in points), "mismatched scaling steps")
                y = [r[metric]*(100 if index else 1) for r in points]
                ax.plot(range(5), y, marker=symbol, color=color, lw=2.3,
                        label=name, mfc="white", mew=1.8)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower left", ncol=2,
               bbox_to_anchor=(.042, .091), fontsize=10, borderpad=.38)
    fig.text(.523, .117, "Workers (threads or ranks)", ha="center", color=MUTED, fontsize=10.4)
    save(fig, out, "scaling")


def timed(path, repeats):
    # Repeat indices and launch positions must form one complete batch.
    groups, positions = defaultdict(dict), set()
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            n, steps, repeat, pos = (int(row[k]) for k in ("n", "steps", "repeat", "position"))
            s = float(row["seconds"])
            key = n, steps, row["variant"]
            slot = n, steps, repeat, pos
            require(isfinite(s) and s > 0 and 0 <= float(row["max_abs_diff"]) <= 1e-12
                    and slot not in positions and repeat not in groups[key]
                    and 1 <= repeat <= repeats, "invalid timing sample")
            groups[key][repeat] = s
            positions.add(slot)
    require(all(len(g) == repeats for g in groups.values()), "missing repeat")
    return {k: median(samples.values()) for k, samples in groups.items()}


def optimization(out):
    timings = timed(DATA/"simd/confirm/timings.csv", 6)
    require(len(timings) == 18, "expected 18 kernel and grid combinations")
    other = timed(DATA/"cache/confirmation/omp.csv", 10)
    before = other[2048, 300, "omp"]
    after = other[2048, 300, "local"]
    drift = 100*(after/before-1)
    fig = page("Vectorization and temporal blocking",
               HOST+"One core   /   Six runs   /   Speedup over the default SSE2 sweep",
               "SERIAL KERNELS",
               f"Separate 16-thread OpenMP test, 2048² × 300 steps. Local pointers changed the median from "
               f"{1000*before:.1f} to {1000*after:.1f} ms ({drift:+.2f}%).")
    variants = [
        ("blocked8", "Depth 8"), ("auto256", "Auto AVX2"), ("avx2", "Manual AVX2"),
        ("avx2_blocked8", "Manual + depth 8"), ("auto256_blocked8", "Auto + depth 8")]
    for col, (n, steps) in enumerate(((1024, 192), (2048, 48), (3072, 24))):
        left = .204 + col*.258
        ax = fig.add_axes([left, .254, .222, .427])
        base = timings[n, steps, "baseline"]
        panel(ax, f"{n}²   /   {steps} steps")
        ax.set(xlim=(.9, 2.07), ylim=(4.5, -.5), xticks=[1., 1.25, 1.5, 1.75, 2.])
        ax.set_yticks(range(5), [name if not col else "" for _, name in variants])
        ax.grid(axis="x", lw=.7)
        ax.spines["left"].set_visible(False)
        ax.axvline(1, color=MUTED, lw=1.1)
        for y, (variant, _) in enumerate(variants):
            ratio = base/timings[n, steps, variant]
            color = TEAL if y == 4 else BLUE
            ax.plot([1, ratio], [y, y], color=color, lw=2.2)
            ax.scatter([ratio], [y], color=color, s=48, zorder=4)
            ax.text(ratio+.053, y, f"{ratio:.2f}×", ha="left", va="center",
                    fontsize=10.6, weight="bold" if y == 4 else "normal", color=color)
        fig.text(left, .146, f"Baseline   {base*1000:.2f} ms", color=MUTED, fontsize=10.5)
    save(fig, out, "optimization")
