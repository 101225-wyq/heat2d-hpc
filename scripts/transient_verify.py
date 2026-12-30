"""Gate accuracy and true-residual traces outside all timed intervals."""
import argparse
from collections import Counter
from pathlib import Path

from direction_report import read, table
from transient_fit import reconstruct, split, X, Y, OLD, NEW
from transient_run import BATCH, CONTROLS, GRIDS, METHODS, folder
from transient_report import TRACE_CASES, check_history, describe, replay, validate

META = ("setup_ns", "total_ns", "selection_ns", "decision_ns", "position", "round")


def audit(root, out):
    from transient_reference import verify
    controls, checks, history = [], [], []
    for case in CONTROLS:
        n, s, m = case
        path = folder(root/"controls", case)
        rows = read(path/"records.csv")
        hist = read(path/"history.csv")
        if [r["method"] for r in hist] != [p for p in METHODS for _ in range(s)] or len(rows) != 4:
            raise ValueError("missing method or unexpected step count")
        delta = verify(path, n, *GRIDS[n], s, m)
        by = {}
        for pos, r in enumerate(rows):
            method = METHODS[pos]
            if (r["method"], r["round"], int(r["position"])) != (method, "0", pos):
                raise ValueError("invalid control order")
            sub = hist[pos*s:(pos+1)*s]
            check_history(sub, s)
            series = [{k: v for k, v in point.items() if k != "method"} for point in sub]
            by[method] = series
            if series != by[r["chosen"]]:
                raise ValueError("adaptive trace differs from corresponding fixed run")
            if method in (X, Y) and case in TRACE_CASES:
                history.extend(dict(n=n, steps=s, mode=m, **row) for row in sub)
            counts = Counter(int(h["iterations"]) for h in series)
            if (max(float(h["residual"]) for h in series) != float(r["residual"]) or
                    max(counts) != int(r["max_iter"]) or
                    sum(k*v for k, v in counts.items()) != int(r["iterations"])):
                raise ValueError("trace disagrees with solve")
            checks.append({**{k: v for k, v in r.items() if k not in META}, "spectral_delta": delta[method],
                           "histogram": " ".join(f"{k}:{v}" for k, v in sorted(counts.items())),
                           "extra": sum(int(h["iterations"])-int(h["first_crossing"]) for h in series)})
        x, y, old, new = rows
        orientation = {X: "X", Y: "Y"}
        controls.append(dict(**describe(case), split=split(s, m), ix=x["iterations"], iy=y["iterations"],
                             old=orientation[old["chosen"]], new=orientation[new["chosen"]],
                             share=new["x_energy_share"], old_iter=old["predicted_iter_ratio"],
                             old_cost=old["predicted_cost_ratio"], new_iter=new["predicted_iter_ratio"],
                             new_cost=new["predicted_cost_ratio"]))
    reconstruct(controls)
    validate(controls, checks, history)
    for name, records in (("controls", controls), ("audit", checks), ("history", history)):
        (out/(name+".csv")).write_text(table(records))


def timing(root, out):
    records = []
    for batch, (cases, rounds) in BATCH.items():
        if not rounds:
            continue
        cpu = int((root/batch/"cpu").read_text())
        for case in cases:
            path = folder(root/batch, case)
            ref = folder(root/"controls", case)
            for fname in ("history.csv", "fields.csv"):
                if (path/fname).read_bytes() != (ref/fname).read_bytes():
                    raise ValueError("repeated fields or traces changed")
            expected = {r["method"]: r for r in read(ref/"records.csv")}
            rows = read(path/"records.csv")
            if len(rows) != 4*rounds:
                raise ValueError("missing timed solve")
            for r in rows:
                base = expected[r["method"]]
                if r.keys() != base.keys() or any(r[k] != base[k] for k in r if k not in META):
                    raise ValueError("repeated diagnostics differ")
                records.append(dict(batch=batch, cpu=cpu, **describe(case), method=r["method"],
                                    **{k: r[k] for k in META}))
    (out/"samples.csv").write_text(table(records))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--controls-only", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    audit(args.raw, args.out)
    if not args.controls_only:
        timing(args.raw, args.out)
        replay(args.out, write=True)
