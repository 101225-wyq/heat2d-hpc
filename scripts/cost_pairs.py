"""Compare whole solves by paired round, keeping the two batches separate."""
import argparse
from pathlib import Path
from statistics import median

from cost_report import CASES, OLD, NEW, X, Y, summarize
from direction_report import read, table
from cost_repeat import RECHECK, subset, validate


def pairs(data, cases_main=CASES, cases_repeat=RECHECK, summarize_main=summarize,
          check_repeat=validate, old_method=OLD, new_method=NEW):
    samples, history, repeat = (read(data/(k+".csv")) for k in ("samples", "history", "repeat"))
    primary = list(summarize_main(samples, history))
    secondary = check_repeat(samples, history, repeat)
    for batch, cases, results, readings in (("primary", cases_main, primary, samples),
                                             ("reverse", cases_repeat, secondary, repeat)):
        for case in cases:
            if case[-1] != 20:
                raise ValueError("paired order bounds require twenty rounds")
            rows = subset(readings, case)
            stats = {r["method"]: r for r in subset(results, case)}
            a, b = stats[old_method], stats[new_method]
            estimates = next(r for r in subset(primary, case) if r["method"] == new_method)
            # compare() has already checked every round and position.
            old, new = ([int(r["total_ns"]) for r in rows if r["method"] == m] for m in (old_method, new_method))
            diffs = sorted((j-i)/1e6 for i, j in zip(old, new))
            if abs(median(diffs)-b["paired_delta_ms"]) > 1e-10:
                raise ValueError("inconsistent pairing")
            yield dict(batch=batch, n=case[0], layout=case[1], rx=case[2], ry=case[3], split=case[4],
                       before=a["chosen"], after=b["chosen"], best_fixed=b["best_fixed"],
                       old_iters=a["iterations"], new_iters=b["iterations"],
                       old_selection_us=a["selection_us"], new_selection_us=b["selection_us"],
                       old_ms=a["total_ms"], new_ms=b["total_ms"],
                       old_p90_ms=a["p90_ms"], new_p90_ms=b["p90_ms"],
                       saved_pct=100*(1-b["total_ms"]/a["total_ms"]), wins=b["wins"],
                       paired_ms=median(diffs), low_ms=diffs[5], high_ms=diffs[14],
                       predicted_iter_ratio=estimates["predicted_iter_ratio"],
                       observed_iter_ratio=stats[X]["iterations"]/stats[Y]["iterations"],
                       predicted_cost_ratio=estimates["predicted_cost_ratio"],
                       observed_cost_ratio=stats[X]["advance_ms"]/stats[Y]["advance_ms"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.write_text(table(list(pairs(args.data))))
