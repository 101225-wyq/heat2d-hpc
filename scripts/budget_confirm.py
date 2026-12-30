"""Repeat every direct-combined job in four fresh A/B blocks, timing only."""
import argparse
from pathlib import Path
from statistics import median

from balance_report import save
from budget_report import check_budget, direct_combined
from budget_run import JOBS, MODES
from selection_report import read_campaign
from selection_run import KEY, collect, ordered_jobs

BLOCKS = ("pair1", "pair2", "pair3", "pair4")
SHORT = [job for job in JOBS if direct_combined(("A", *job))]
HEADER = KEY[1:] + ("control pairs wins lower_medians median_paired_saving "
                    "min_batch_saving median_batch_saving max_batch_saving").split()


def schedule():
    return (job for job in ordered_jobs(SHORT) if job[0] == "time")


def summarize(directory):
    return compare_blocks(directory, BLOCKS, SHORT, schedule, MODES, check_budget)


def compare_blocks(directory, blocks, jobs, order, modes, check):
    results = {job: {control: ([], []) for control in modes[:-1]} for job in jobs}
    for block in blocks:
        runs, _ = read_campaign(directory/block, order, modes, check)
        for (_, *job), times in runs.items():
            new = times[modes[-1]]
            for control, (pairs, batches) in results[tuple(job)].items():
                old = times[control]
                pairs.extend(1-a/b for a,b in zip(new, old, strict=True))
                batches.append(1-median(new)/median(old))
    rows = []
    for job, contrasts in results.items():
        for control, (pairs, batches) in contrasts.items():
            rows.append((*job, control, len(pairs), sum(x>0 for x in pairs),
                         sum(x>0 for x in batches), median(pairs), min(batches),
                         median(batches), max(batches)))
    return rows


def run_comparison(blocks, order, prefix, summarize, label):
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    run = actions.add_parser("collect")
    run.add_argument("build", type=Path)
    run.add_argument("directory", type=Path)
    run.add_argument("--power", default="unrecorded")
    report = actions.add_parser("report")
    report.add_argument("directory", type=Path)
    report.add_argument("table", type=Path)
    args = parser.parse_args()
    if args.action == "collect":
        args.directory.mkdir(parents=True, exist_ok=False)
        for block in blocks:
            print(block, flush=True)
            collect(args.build, args.directory/block, args.power, order, prefix,
                    "Timing only, per mode and batch: 1 warmup and 8 solves")
    else:
        rows = summarize(args.directory)
        save(args.table, HEADER, rows)
        for row in rows:
            if row[5] == "v2":
                print(*row[:5], f"{label} wins {row[7]}/{row[6]}, lower medians {row[8]}/{2*len(blocks)}, "
                      f"median paired saving {row[9]:+.2%}")


if __name__ == "__main__":
    run_comparison(BLOCKS, schedule, "budget-", summarize, "V3")
