"""Validate the Heat2D cache experiment, summarize medians and plot sample ranges."""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median


SIZES = (1024, 2048)
THREADS = (1, 2, 4, 8, 16)
DEPTHS = (1, 2, 4, 8)


def load(directory):
    groups = defaultdict(dict)
    triad_size = set()
    for name in ("timing", "triad"):
        with (directory / f"{name}.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                n, p, trial = map(int, (row["n"], row["threads"], row["repeat"]))
                t, diff = float(row["seconds"]), float(row["max_abs_diff"])
                if not (0 < t < math.inf and 0 <= diff <= 1e-12):
                    raise ValueError(f"bad time or result in {name}.csv")
                if name == "triad":
                    steps = int(row["passes"])
                    triad_size.add((n, steps))
                    key = n, steps, "triad", p, 0
                    gbps = 24 * n * steps / t / 1e9
                    if min(n, steps) < 1 or not math.isclose(float(row["logical_gbps"]), gbps):
                        raise ValueError("invalid triad size, pass count or logical GB/s")
                else:
                    key = n, int(row["steps"]), row["variant"], p, int(row["depth"])
                if trial in groups[key]:
                    raise ValueError(f"duplicate repeat {trial} for {key}")
                groups[key][trial] = t

    if triad_size != {(8388608, 16)}:
        raise ValueError("expected one Triad setup")
    m, passes = triad_size.pop()
    expected = {(m, passes, "triad", p, 0) for p in THREADS}
    for n in SIZES:
        expected.add((n, 60, "serial", 1, 0))
        expected.update((n, 60, "blocked", 1, d) for d in DEPTHS)
        expected.update((n, 60, v, p, 0) for p in THREADS for v in ("omp", "local"))
    if groups.keys() != expected:
        raise ValueError(f"unexpected or missing setups: {groups.keys() ^ expected}")
    for key, times in groups.items():
        if times.keys() != {1, 2, 3, 4, 5}:
            raise ValueError(f"expected repeats 1 to 5 for {key}")
    return groups, (m, passes)


def report(directory):
    groups, triad = load(directory)
    measures = {}
    with (directory / "summary.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow("n steps variant threads depth repeats median_s min_s max_s speedup gupdates_s logical_gbps".split())
        for key in sorted(groups):
            n, steps, variant, p, depth = key
            times = groups[key].values()
            t = median(times)
            speedup = updates = gbps = ""
            if variant == "triad":
                factor = 24 * n * steps / 1e9
                gbps = factor / t
            else:
                baseline = "serial" if variant in ("serial", "blocked") else "omp"
                base = median(groups[n, steps, baseline, p, 0].values())
                speedup = base / t
                updates = n * n * steps / 1e9 / t
                factor = base if baseline == "serial" else n * n * steps / 1e9
            writer.writerow([*key, len(times), t, min(times), max(times), speedup, updates, gbps])
            measures[key] = factor / t, factor / max(times), factor / min(times)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def curve(ax, x, keys, label, color):
        values, lo, hi = zip(*(measures[k] for k in keys))
        ax.plot(x, values, "o-", label=label, color=color)
        ax.fill_between(x, lo, hi, color=color, alpha=0.17)

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    fig.suptitle("Heat2D    /    Median and range over five runs", weight="bold")
    a.axhline(1, color="gray", ls="--", lw=1)
    for n, color in zip(SIZES, ("#006e75", "#b55218")):
        curve(a, DEPTHS, [(n, 60, "blocked", 1, d) for d in DEPTHS], f"{n} × {n}", color)
    for v, label, color in [("omp", "Original", "#006e75"), ("local", "Local pointers", "#b55218")]:
        curve(b, THREADS, [(2048, 60, v, p, 0) for p in THREADS], label, color)
    curve(c, THREADS, [(*triad, "triad", p, 0) for p in THREADS], "Triad", "#4b58a3")
    a.set(title="Serial time blocking", xlabel="Depth", ylabel="Speedup vs original", xticks=DEPTHS)
    b.set(title="OpenMP   /   2048 × 2048", xlabel="Threads", ylabel="GUpdates/s", xticks=THREADS, ylim=(0, None))
    c.set(title="Triad", xlabel="Threads", ylabel="Logical GB/s", xticks=THREADS, ylim=(0, None))
    for ax in (a, b, c):
        ax.grid(alpha=0.2)
        if ax is not c:
            ax.legend(frameon=False)
    fig.savefig(directory / "cache.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    try:
        report(parser.parse_args().directory)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))
