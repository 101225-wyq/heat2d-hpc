"""Plot six-solve group times, pair order and predecessor effects."""
import argparse
import csv
from itertools import product
from math import ceil, isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from front_plot import BLUE, GRID, INK, MUTED, TEAL

SCOPES = {"fresh": "Fresh job", "shared": "Shared job"}
POLICIES = {"F": BLUE, "e": TEAL}
ROWS = tuple(product(SCOPES, POLICIES))


def load(directory):
    def indexed(name, columns, expected):
        data = {}
        with (directory/name).open(newline="") as f:
            for row in csv.DictReader(f):
                key = tuple(row[col] for col in columns)
                if key in data:
                    raise ValueError(f"duplicate {name} row {key}")
                data[key] = row
        if data.keys() != set(expected):
            raise ValueError(f"missing or unexpected rows in {name}")
        return data

    summary = indexed("summary.csv", ("scope", "mode"), ROWS)
    order = indexed("order.csv", ("scope", "first"), product(SCOPES, ("F", "e", "all")))
    states = indexed("transition.csv", ("scope", "previous", "mode"),
                     product(SCOPES, POLICIES, POLICIES))
    for key, row in summary.items():
        low, mid, high = (float(row[k]) for k in ("p10_ms", "median_ms", "p90_ms"))
        if (not 0 < low <= mid <= high or not isfinite(high) or int(row["n"]) != 64
                or not 0 <= int(row["hits"]) <= (64 if key[1] == "e" else 0)):
            raise ValueError(f"invalid group times {key}")
    for key, row in order.items():
        n = int(row["n"])
        if (n != (64 if key[1] == "all" else 32) or not 0 <= int(row["e_wins"]) <= n
                or not isfinite(float(row["median_saved_ms"]))):
            raise ValueError(f"invalid paired times {key}")
    for scope in SCOPES:
        if sum(int(order[scope, p]["e_wins"]) for p in POLICIES) != int(order[scope, "all"]["e_wins"]):
            raise ValueError(f"inconsistent win counts for {scope}")
    for key, row in states.items():
        first, total = float(row["first_ms"]), float(row["median_ms"])
        if int(row["n"]) != 12 or not 0 < first <= total or not isfinite(total):
            raise ValueError(f"invalid transition {key}")
    return summary, order, states


def text(fig, x, y, s, color=INK, *, size=11, bold=False, right=False):
    fig.text(x, y, s, color=color, fontsize=size, weight="bold" if bold else "normal",
             ha="right" if right else "left", va="center")


def panel(fig, left, bottom, width, height, rows=4):
    ax = fig.add_axes([left, bottom, width, height])
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.set(ylim=(rows-.5, -.5), yticks=[])
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.tick_params(length=0, pad=5, labelsize=9)
    ax.margins(x=.12)
    return ax


def row_labels(fig, bottom, height, col):
    text(fig, .034, bottom+height+.018, "Launch", bold=True)
    text(fig, .165, bottom+height+.018, col, bold=True)
    for j, (scope, policy) in enumerate(ROWS):
        y = bottom+height*(3.5-j)/4
        if not j % 2:
            text(fig, .034, y, SCOPES[scope], bold=True)
        text(fig, .165, y, policy, POLICIES[policy], bold=True)
        yield j, y, scope, policy


def times(fig, summary):
    text(fig, .034, .827, "01    Group time for six solves", size=15, bold=True)
    text(fig, .964, .827, "64 groups per row    /    Lower is faster", MUTED, right=True)
    bottom, height = .634, .133
    ax = panel(fig, .261, bottom, .366, height)
    text(fig, .261, bottom+height+.018, "P10 to P90 with median (ms)", bold=True)
    cols = (.704, .793, .876, .964)
    for x, name in zip(cols, ("P10", "Median", "P90", "Swaps"), strict=True):
        text(fig, x, bottom+height+.018, name, right=True, bold=True)
    ax.axhline(1.5, xmin=(.034-.261)/.366, xmax=(.964-.261)/.366, clip_on=False, color=GRID, lw=1)
    for j, y, scope, policy in row_labels(fig, bottom, height, "Policy"):
        row, color = summary[scope, policy], POLICIES[policy]
        q = [float(row[k]) for k in ("p10_ms", "median_ms", "p90_ms")]
        ax.plot([q[0], q[2]], [j, j], color=color, marker="|", ms=10, lw=2.5)
        ax.scatter(q[1], j, color=color, s=82, edgecolor="white", zorder=3)
        for i, t in enumerate(q):
            text(fig, cols[i], y, f"{t:.2f}", right=True, bold=i == 1)
        text(fig, cols[3], y, row["hits"], right=True)


def paired(fig, order):
    text(fig, .034, .566, "02    Effect of running order", size=15, bold=True)
    text(fig, .964, .566, "Median of paired differences (F − e, ms)    /    Positive favors e",
         MUTED, right=True)
    limit = max(1, ceil(max(abs(float(row["median_saved_ms"])) for row in order.values())*1.1))
    bottom, height = .424, .082
    for x, key, heading in ((.169, "F", "F first"), (.44, "e", "e first"), (.711, "all", "All pairs")):
        ax = panel(fig, x, bottom, .113, height, rows=2)
        ax.set(xlim=(-limit, limit), xticks=[-limit, 0, limit])
        ax.axvline(0, color=MUTED, lw=1)
        text(fig, x, bottom+height+.018, heading, bold=True)
        text(fig, x+.181, bottom+height+.018, "F − e", bold=True, right=True)
        text(fig, x+.253, bottom+height+.018, "e wins", bold=True, right=True)
        for j, scope in enumerate(SCOPES):
            row = order[scope, key]
            delta = float(row["median_saved_ms"])
            color = TEAL if delta > 0 else BLUE if delta < 0 else MUTED
            y = bottom+height*(1.5-j)/2
            if key == "F":
                text(fig, .034, y, SCOPES[scope], bold=True)
            ax.barh(j, delta, color=color, height=.4)
            text(fig, x+.181, y, f"{delta:+.2f}", color, bold=True, right=True)
            text(fig, x+.253, y, f"{row['e_wins']}/{row['n']}", right=True)


def transitions(fig, states):
    text(fig, .034, .352, "03    Does the previous group matter?", size=15, bold=True)
    text(fig, .964, .352, "Pair boundaries 2→3, 4→5 and 6→7    /    12 observations per cell",
         MUTED, right=True)
    text(fig, .034, .318, "Each row fixes the current policy. The first solve finishes before any "
         "decision to swap CPUs in the current group.", MUTED)
    bottom, height = .114, .142
    rows = list(row_labels(fig, bottom, height, "Current"))
    for x, field, title in ((.261, "median_ms", "Group median (ms)"),
                            (.633, "first_ms", "First solve median (ms)")):
        ax = panel(fig, x, bottom, .172, height)
        text(fig, x, bottom+height+.018, title, bold=True)
        for offset, prev in ((.253, "F"), (.331, "e")):
            text(fig, x+offset, bottom+height+.018, "After "+prev, POLICIES[prev], right=True, bold=True)
        ax.axhline(1.5, color=GRID, lw=1)
        for j, y, scope, mode in rows:
            a, b = (float(states[scope, prev, mode][field]) for prev in POLICIES)
            ax.plot([a, b], [j, j], color="#93aabd", lw=2.5)
            ax.scatter(a, j, color=BLUE, s=82, edgecolor="white", zorder=3)
            ax.scatter(b, j, color=TEAL, marker="D", s=44, edgecolor="white", zorder=4)
            text(fig, x+.253, y, f"{a:.2f}", BLUE, right=True)
            text(fig, x+.331, y, f"{b:.2f}", TEAL, right=True)
    text(fig, .034, .054, "Fresh job starts new MPI processes and runs a warmup before each group. "
         "Shared job reuses the same processes for eight groups after one warmup.", MUTED, size=10)
    text(fig, .034, .029, "Group time includes online monitoring when enabled, CPU swaps and restoration. "
         "MPI startup, warmup and numerical checks are excluded.", MUTED, size=10)


def plot(directory, output):
    summary, order, states = load(directory)
    plt.rcParams.update({"xtick.color": MUTED, "axes.edgecolor": GRID})
    fig = plt.figure(figsize=(15, 12))
    text(fig, .034, .951, "Heat2D   /   Does reusing an MPI job change the result?", size=21, bold=True)
    text(fig, .034, .910, "2048 × 2048 interior points     /     96 steps per solve     /     "
         "4 MPI ranks × 2 OpenMP threads     /     16 blocks", size=12)
    text(fig, .034, .875, "F    Fixed placement", BLUE, bold=True)
    text(fig, .264, .875, "e    Swap CPUs within each rank after two consecutive solves above 100 ms", TEAL, bold=True)
    times(fig, summary)
    paired(fig, order)
    transitions(fig, states)
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
