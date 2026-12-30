"""Replay paired mixed-wall runs. No MPI, NumPy or plotting dependencies."""
import argparse
from pathlib import Path
from statistics import median, quantiles

from mixed_hybrid_report import expect, read, worker_totals, write
from mixed_overlap_run import BLOCKS, CASES, JOBS, MODES, RECORDS, WORKERS, plan

SUMMARY = ("N layout mode ranks threads steps blocks median_ms p90_ms total_ms mpi_ms "
           "post_ms wait_ms halo_ms step_ms compute_ms imbalance profile_ratio "
           "ratio wins ratio_split wins_split mpi_ratio mpi_wins max_current max_previous").split()
BATCH = "batch N layout mode blocks median_ms p90_ms mpi_ms ratio wins".split()


def load(source):
    return load_campaign(source, list(plan()), WORKERS)


def load_campaign(source, schedule, columns, diagnostics=None, *, placements=None, by_slot=False):
    jobs = read(source/"jobs.csv", JOBS)
    records = read(source/"records.csv", RECORDS)
    workers = read(source/"workers.csv", columns)
    count = sum(len(cases) for _, _, cases in schedule)
    if (len(jobs), len(records), len(workers)) != (len(schedule), count, 8*count):
        raise ValueError("incomplete overlap campaign")
    cpus = [r["cpu"] for r in workers[:8]]
    if len(set(cpus)) != 8:
        raise ValueError("duplicate CPU")
    samples = {}
    i = 0
    for block, first, cases in schedule:
        if placements is not None:
            cpus = placements[block]
        job = jobs[block-1]
        expect(job, block=block, profile_first=first)
        if not (1 <= job["attempt"] <= 30 and job["mean_busy"] <= .05
                and job["mean_busy"] <= job["peak_busy"]+1e-12 and job["peak_busy"] <= .25):
            raise ValueError("invalid idle window")
        elapsed = 0
        for slot, pos, n, label, mode in cases:
            r = records[i]
            expect(r, block=block, slot=slot, position=pos, ranks=4, threads=2, N=n,
                   steps=96, layout=label, mode=mode, profile_first=first)
            if not (0 < r["advance_s"] <= r["total_s"] and r["profile_s"] > 0
                    and max(r[k] for k in RECORDS[-4:]) <= 1e-12):
                raise ValueError("bad trial or field mismatch")
            elapsed += r["total_s"] + r["profile_s"]
            group = workers[8*i:8*i+8]
            i += 1
            r.update(worker_totals(group, block, 4, n, label, cpus, r["profile_s"]))
            for w in group:
                expect(w, mode=mode)
                if (abs(w["exchange_s"]-w["post_s"]-w["wait_s"]-w.get("test_s", 0)) > 1e-12
                        or bool(w["post_s"]) != (mode != "blocking" and w["thread"] == 0)
                        or bool(w["wait_s"]) != (w["thread"] == 0)):
                    raise ValueError("inconsistent MPI phases")
            # Maxima need not belong to the same rank. Never sum the maxima.
            for k in ("post", "wait", "compute"):
                r[k+"_ms"] = 1000*max(w[k+"_s"] for w in group)
            if diagnostics is not None:
                diagnostics(r, group)
            key = (n, label, mode, block, slot) if by_slot else (n, label, mode, block)
            if key in samples:
                raise ValueError("duplicate campaign record")
            samples[key] = r
        if elapsed > job["job_s"] + 1e-6:
            raise ValueError("timings exceed job duration")
    return samples


def report(source, output):
    data = load(source)
    summary, batches = [], []
    for n, label in CASES:
        for mode in MODES:
            rows = [data[n, label, mode, b] for b in range(1, BLOCKS+1)]

            def paired(group, field="advance_s", base="blocking"):
                ratios = [r[field]/data[n, label, base, r["block"]][field] for r in group]
                return median(ratios), sum(x < 1 for x in ratios)

            def timing(group):
                times = [r["advance_s"]*1000 for r in group]
                return median(times), quantiles(times, n=10, method="inclusive")[-1]

            def mid(key):
                return median(r[key] for r in rows)

            summary.append([n, label, mode, 4, 2, 96, len(rows), *timing(rows),
                            1000*mid("total_s"), mid("exchange_ms"), mid("post_ms"),
                            mid("wait_ms"), mid("halo_wait_ms"), mid("step_wait_ms"),
                            mid("compute_ms"), mid("imbalance"),
                            median(r["profile_s"]/r["advance_s"] for r in rows),
                            *paired(rows), *paired(rows, base="split"), *paired(rows, "exchange_ms"),
                            max(max(r["max_current"], r["profile_current"]) for r in rows),
                            max(max(r["max_previous"], r["profile_previous"]) for r in rows)])
            for j in range(0, BLOCKS, 6):
                group = rows[j:j+6]
                batches.append([1+j//6, n, label, mode, len(group), *timing(group),
                                median(r["exchange_ms"] for r in group), *paired(group)])
    output.mkdir(parents=True, exist_ok=True)
    write(output/"summary.csv", SUMMARY, summary)
    write(output/"batches.csv", BATCH, batches)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.source, args.output)
