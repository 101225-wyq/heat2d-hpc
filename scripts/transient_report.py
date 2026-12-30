"""Recheck the numerical gates and rebuild timing tables without NumPy."""
import argparse
from collections import Counter, defaultdict
from math import ceil
from pathlib import Path
from statistics import median

from direction_report import read, table
from transient_fit import reconstruct, key, X, Y, OLD, NEW, ROOT
from transient_run import BATCH, CASES, CONTROLS, GRIDS, METHODS

TRACE_CASES = CASES+((32, 36, "tilt-x"), (32, 44, "y"))


def describe(case):
    n, s, m = case
    lay, rx, ry = GRIDS[n]
    return dict(n=n, layout=lay, rx=rx, ry=ry, steps=s, mode=m)


def check_history(hist, steps):
    if len(hist) != steps:
        raise ValueError("incomplete history")
    for i, r in enumerate(hist, 1):
        count = int(r["iterations"])
        crossing = int(r["first_crossing"])
        if not (int(r["step"]) == i and 2 <= crossing <= count <= 2000 and
                0 <= float(r["residual"]) <= 1e-13 < float(r["first"]) < 1 and
                0 <= float(r["penultimate"]) < 1 and
                ((float(r["penultimate"]) <= 1e-13) == (crossing < count) or crossing < count-1)):
            raise ValueError("invalid convergence history")


def validate(controls, checks, history):
    if len(checks) != 4*len(CONTROLS):
        raise ValueError("incomplete audits")
    details = defaultdict(list)
    for r in history:
        details[key(r), r["method"]].append(r)
    if set(details) != {(c, p) for c in TRACE_CASES for p in (X, Y)}:
        raise ValueError("unexpected history set")
    for i, case in enumerate(CONTROLS):
        n, steps, mode = case
        name, rx, ry = GRIDS[n]
        c = controls[i]
        if key(c) != case or any(str(c[k]) != str(v) for k, v in describe(case).items()):
            raise ValueError("changed grid")
        fixed = {}
        for j, r in enumerate(checks[4*i:4*i+4]):
            auto = j >= 2
            method = METHODS[j]
            pc = method if not auto else {"X": X, "Y": Y}[c["old" if j == 2 else "new"]]
            if (r["method"], r["chosen"], r["layout"], r["mode"]) != (method, pc, name, mode):
                raise ValueError("method, choice or condition changed")
            if not ((int(r["nx"]), int(r["ny"]), int(r["rx"]), int(r["ry"])) == (n, n, rx, ry)
                    and int(r["steps"]) == steps and float(r["rtol"]) == 1e-13 and float(r["budget"]) == .003
                    and 0 < float(r["error"]) <= .003 and 0 <= float(r["residual"]) <= 1e-13
                    and all(0 <= float(r[k]) < 1e-12 for k in ("node", "region", "global"))
                    and 0 <= float(r["cumulative"]) < 1e-11
                    and all(0 <= float(r[k]) < 1e-9 for k in ("field_delta", "transpose_delta", "spectral_delta"))):
                raise ValueError("accuracy, heat or input gate failed")
            chain = 3 if n == 30 else 4
            if (any(int(r[k]) != (chain if auto else 0)
                    for k in ("strong_x", "strong_y", "run_x", "run_y", "sweep_x", "sweep_y")) or
                    int(r["transient_used"]) != int(j == 3) or int(r["geometry_used"]) != int(auto) or
                    float(r["x_energy_share"]) != (float(c["share"]) if j == 3 else 0)):
                raise ValueError("feature mismatch")
            for k in ("iter", "cost"):
                v = float(c[("new_" if j == 3 else "old_")+k]) if auto else 0
                if float(r["predicted_"+k+"_ratio"]) != v:
                    raise ValueError("inconsistent cost prediction")
            bins = dict(tuple(map(int, s.split(":"))) for s in r["histogram"].split())
            count = int(r["iterations"])
            if not (min(bins) >= 2 and min(bins.values()) > 0 and sum(bins.values()) == steps
                    and sum(a*b for a, b in bins.items()) == count == int(c["ix" if pc == X else "iy"])
                    and max(bins) == int(r["max_iter"]) <= 2000 and 0 <= int(r["extra"]) <= count):
                raise ValueError("invalid counts")
            if not auto:
                fixed[pc] = r
                if case in TRACE_CASES:
                    trace = details[case, pc]
                    check_history(trace, steps)
                    if (Counter(int(h["iterations"]) for h in trace) != bins or
                            max(float(h["residual"]) for h in trace) != float(r["residual"]) or
                            sum(int(h["iterations"])-int(h["first_crossing"]) for h in trace) != int(r["extra"])):
                        raise ValueError("inconsistent history")
            elif any(r[k] != fixed[pc][k] for k in ("iterations", "residual", "error", "histogram", "extra",
                                                     "node", "region", "global", "cumulative", "spectral_delta")):
                raise ValueError("selection differs from fixed run")
        if abs(float(fixed[X]["error"])-float(fixed[Y]["error"])) >= 1e-9:
            raise ValueError("inconsistent terminal errors")
    print(len(checks), "two-layer checks,", sum(int(r["steps"]) for r in checks), "audited steps per orientation")
    for k in ("error", "residual", "node", "region", "global", "cumulative", "field_delta",
              "transpose_delta", "spectral_delta"):
        print(k, max(float(r[k]) for r in checks))
    print("extra iterations (fixed actions only)", sum(int(r["extra"]) for r in checks if r["method"] in (X, Y)))


def timing_groups(rows):
    records = iter(rows)
    cpu = int(rows[0]["cpu"])
    if cpu < 0:
        raise ValueError("invalid CPU")
    grouped = defaultdict(list)
    for batch, (cases, rounds) in BATCH.items():
        for case in cases:
            for rnd in range(rounds):
                for pos, offset in enumerate((0, 1, 3, 2)):
                    r = next(records, None)
                    method = METHODS[(rnd+offset) % 4]
                    if (not r or r["batch"] != batch or int(r["cpu"]) != cpu or
                            any(r[k] != str(v) for k, v in describe(case).items()) or
                            (int(r["round"]), int(r["position"]), r["method"]) != (rnd+1, pos, method)):
                        raise ValueError("incomplete or misordered timings")
                    setup, total, choice, decision = (int(r[k+"_ns"]) for k in ("setup", "total", "selection", "decision"))
                    if not (0 < setup < total and (0 < decision <= choice < setup if method in (OLD, NEW)
                                                  else choice == decision == 0)):
                        raise ValueError("invalid timestamps")
                    grouped[batch, case, method].append(r)
    if next(records, None) is not None:
        raise ValueError("extra timing")
    return grouped


def summary(lookup, grouped, case, batches):
    c = lookup[case]
    result = dict(c)
    def count(axis):
        return int(c["ix" if axis == "X" else "iy"])
    def series(p, k):
        return [int(r[k+"_ns"]) for b in batches for r in grouped[b, case, p]]
    for p, name in zip(METHODS, ("x", "y", "old", "new")):
        total = series(p, "total")
        result[name+"_ms"] = median(total)/1e6
        result[name+"_p90"] = sorted(total)[ceil(len(total)*.9)-1]/1e6
        result[name+"_us"] = median(series(p, "selection"))/1e3
        result[name+"_advance"] = median(t-v for t, v in zip(total, series(p, "setup")))/1e6
    old, new = series(OLD, "total"), series(NEW, "total")
    result.update(old_iters=count(c["old"]), new_iters=count(c["new"]), rounds=len(old),
                  best="X" if result["x_ms"] < result["y_ms"] else "Y",
                  saved_pct=100*(1-median(new)/median(old)), wins=sum(b<a for a, b in zip(old, new)),
                  delta_ms=median(b-a for a, b in zip(old, new))/1e6,
                  fixed_x_wins=sum(x<y for x, y in zip(series(X, "total"), series(Y, "total"))))
    return result


def totals(label, rows):
    def total(k):
        return sum(r[k] for r in rows)
    print(label, len(rows), "cases", sum(r["old"] != r["new"] for r in rows), "changes")
    print("fixed X / Y sums ms", total("x_ms"), total("y_ms"))
    for p in ("old", "new"):
        print(p, "iters", total(p+"_iters"), "median selection us", median(r[p+"_us"] for r in rows),
              "total ms", total(p+"_ms"), "hits", sum(r[p] == r["best"] for r in rows),
              "advance ratio MAE", sum(abs(float(r[p+"_cost"])-r["x_advance"]/r["y_advance"]) for r in rows)/len(rows))
    print("saved %", 100*(1-total("new_ms")/total("old_ms")), "paired wins", total("wins"), "/", total("rounds"))


def replay(data, write=False):
    controls = read(data/"controls.csv")
    reconstruct(controls)
    validate(controls, read(data/"audit.csv"), read(data/"history.csv"))
    lookup = {key(c): c for c in controls}
    samples = read(data/"samples.csv")
    grouped = timing_groups(samples)
    print(len(samples), "timings, CPU", samples[0]["cpu"])
    main = ("forward", "reverse")
    rows = [summary(lookup, grouped, c, main) for c in CASES]
    prior = [summary(lookup, grouped, c, main+("prior",)) for c in CASES[:2]]
    batches = [dict(batch=b, **summary(lookup, grouped, c, (b,))) for b in (*main, "prior") for c in BATCH[b][0]]
    for name, items in (("summary", rows), ("prior", prior), ("batches", batches)):
        path = data/(name+".csv")
        if write:
            path.write_text(table(items))
        elif path.read_text() != table(items):
            raise ValueError("summary mismatch: "+name)
    for b in main:
        totals(b, [r for r in batches if r["batch"] == b])
    totals("combined", rows)
    totals("excluding prior", rows[2:])
    totals("changed", [r for r in rows if r["old"] != r["new"]])
    totals("unseen dt", [r for r in rows if r["split"] == "interpolated"])
    for r in prior:
        print("prior pooled", key(r), *[r[k] for k in ("old", "new", "best", "old_iters", "new_iters",
              "old_us", "new_us", "old_ms", "new_ms", "old_p90", "new_p90", "saved_pct", "wins",
              "delta_ms", "fixed_x_wins")])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT/"transient")
    replay(p.parse_args().data)
