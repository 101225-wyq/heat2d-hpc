"""Validate the archived experiment before computing any performance statistic."""
import argparse
from collections import defaultdict
from math import ceil, isclose, isfinite, log
from pathlib import Path
from statistics import median

from direction_report import read, table
from material_parallel_run import BACKENDS, FIELDS, LAYOUTS, SIZES, schedule
from material_interface import LEVELS, LAYOUTS as WALLS

PHASES = FIELDS[10:17]


def require(ok, where):
    if not ok:
        raise ValueError(f"invalid material evidence: {where}")


def check_heat(data):
    rows = read(data/"balance.csv")
    expected = [(b, w, case) for b, workers in (("omp", (1, 2, 4, 8)), ("mpi", range(1, 6)))
                for w in workers for case in ("aligned", "shifted", "crossing", "enclosed", "stairs", "single")]
    require(len(rows) == len(expected), "heat count")
    for r, (b, w, case) in zip(rows, expected):
        ny = 5 if case == "single" else 11
        key = b, w, case
        require((r["backend"], int(r["workers"]), r["case"]) == key and
                (int(r["cols"]), int(r["rows"]), int(r["parts"]), int(r["steps"])) ==
                (9, ny, min(ny, w), 100), key)
        require(all(isfinite(float(v)) for k, v in r.items() if k not in ("backend", "case"))
                and float(r["dt"]) > 0 and float(r["abs_interface"]) > 0, key)
        for k in ("current", "previous", "node", "region", "slab", "step", "cumulative"):
            require(0 <= float(r["max_"+k]) <= 1e-12, (key, k))
        require((float(r["abs_cut"]) > 0) == (w > 1), key)
        if case in ("aligned", "single", "shifted", "crossing"):
            require((float(r["abs_overlap"]) > 0) == (w > 1 and case in ("aligned", "single")), key)


def check_scale(data):
    rows = read(data/"scale.csv")
    expected = [(b, n, m) for b in ("omp", "mpi") for n in SIZES for m in LAYOUTS]
    require(len(rows) == len(expected), "scale count")
    dt = {}
    for r, (b, n, m) in zip(rows, expected):
        require((r["backend"], int(r["n"]), r["layout"]) == (b, n, m)
                and int(r["steps"]) == 48 and 0 < float(r["dt"]) == dt.setdefault((n, m), float(r["dt"]))
                and all(isfinite(float(v)) for k, v in r.items() if k not in ("backend", "layout")),
                (b, n, m))
        for k in ("current", "previous", "node", "region", "slab", "step", "cumulative"):
            limit = 1e-11 if k == "cumulative" else 1e-12
            require(0 <= float(r["max_"+k]) <= limit, (b, n, m, k))
        overlap = float(r["abs_overlap"])
        require(float(r["abs_interface"]) > 0 and float(r["abs_cut"]) > 0 and
                (overlap == float(r["abs_interface"]) if m == "aligned" else overlap == 0), (b, n, m))
    return dt


def check_interface(data):
    rows = read(data/"interface.csv")
    require(len(rows) == 18, "interface count")
    for i, layout in enumerate(WALLS):
        group = rows[6*i:6*i+6]
        for j, r in enumerate(group):
            n = 15 if j < 2 else LEVELS[j-2]
            shape = (n+1, 8) if layout == "cross-cut" else (8, n+1)
            contrast = [(1, 1000), (1000, 1)][j] if j < 2 else (1, 4)
            require(r["layout"] == layout and r["case"] == ("steady" if j < 2 else "transient")
                    and (int(r["cols"]), int(r["rows"])) == shape
                    and int(r["first_upper_or_right"]) == (n+1)//2 + int(layout == "one-row-off")
                    and (float(r["k_left_or_bottom"]), float(r["k_right_or_top"])) == contrast
                    and r["csv_identical"] == "1" and r["mpi_ranks"] == r["omp_threads"] == "4"
                    and float(r["dt"]) > 0 and float(r["steps"]) > 0
                    and all(isfinite(float(v)) for k, v in r.items() if v and k not in
                            ("case", "layout", "normal")), (layout, j))
            for k, order in (("max_error", "order_max"), ("l2_error", "order_l2"),
                             ("relative_flux_error", "order_flux")):
                err = float(r[k])
                require(err >= 0 and (err < 1e-10 if j < 2 else err > 0), k)
                if j >= 3:
                    rate = log(float(group[j-1][k])/err)/log(n/LEVELS[j-3])
                    require(isclose(float(r[order]), rate) and (j < 4 or 1.85 < rate < 2.15), k)
            if j < 2:
                for k in ("relative_neighbor_jump", "relative_cut_flux_error"):
                    require(0 <= float(r[k]) < 1e-10, k)
            if j == 5:
                require(float(r["max_error"]) < .001 and float(r["relative_flux_error"]) < 5e-5, layout)


def summarize(data):
    check_heat(data)
    check_interface(data)
    samples = read(data/"samples.csv")
    groups, dt = defaultdict(list), check_scale(data)
    require(len(samples) == 432, "sample count")
    it = iter(samples)
    loads = read(data/"load.csv")
    require(len(loads) == 36, "load count")
    for load, (batch, block, slot, b, cases) in zip(loads, schedule()):
        key = list(map(str, (batch, block, slot, b)))
        require([load[k] for k in FIELDS[:4]] == key and 1 <= int(load["attempt"]) <= 30
                and 0 <= float(load["mean_busy"]) <= min(.05, float(load["peak_busy"]))
                and 0 <= float(load["peak_busy"]) <= .25, "idle gate")
        for n, m in cases:
            for trace in (0, 1):
                r = next(it)
                require(list(r) == FIELDS and [r[k] for k in FIELDS[:7]] == key+[str(n), m, "48"]
                        and int(r["trace"]) == trace, "schedule")
                p = {k: float(r[k]) for k in FIELDS[7:]}
                require(all(isfinite(v) and v >= 0 for v in p.values()) and p["seconds"] > 0
                        and p["dt"] == dt[n, m]
                        and max(p["max_current"], p["max_previous"]) <= 1e-12, "solution")
                active = set()
                if trace:
                    active = {"compute", "setup"}
                    if b == "omp":
                        active.add("wait")
                    if b == "mpi":
                        active.update(PHASES)
                require(all((p[k] > 0) == (k in active) and p[k] <= p["seconds"] for k in PHASES),
                        ("profile", key, n, m))
                groups[n, m, b, trace].append(p)
    result = []
    for n in SIZES:
        for m in LAYOUTS:
            for b in BACKENDS:
                times = [r["seconds"] for r in groups[n, m, b, 0]]
                traces = groups[n, m, b, 1]
                mid = median(times)
                if b == "serial":
                    base = times
                speed = median(base)/mid
                coord = [sum(r[k] for k in ("scatter", "wait", "halo", "reduce", "gather"))/r["seconds"]
                         for r in traces]
                result.append(dict(backend=b, n=n, layout=m, samples=len(times), median_ms=1000*mid,
                                   p90_ms=1000*sorted(times)[ceil(.9*len(times))-1],
                                   mlups=n*n*48/1e6/mid, speedup=speed, efficiency=speed/(1 if b=="serial" else 4),
                                   paired_wins=sum(t < s for t, s in zip(times, base)),
                                   trace_ms=1000*median(r["seconds"] for r in traces),
                                   **{k+"_ms": 1000*median(r[k] for r in traces) for k in PHASES},
                                   coord_pct=100*median(coord), batch1_ms=1000*median(times[:6]),
                                   batch2_ms=1000*median(times[6:])))
    return table(result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path("evidence/material-parallel"))
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = summarize(args.data).encode()
    target = args.data/"summary.csv"
    if args.write:
        target.write_bytes(result)
    require(target.read_bytes() == result, "summary.csv")
    print("54 balances, 12 scale audits, 18 wall cases, 216 timed + 216 diagnostic samples, 18 groups verified")
