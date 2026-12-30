"""End-to-end replay plus negative tests for the material MPI clock and input checks."""
import csv
import gzip
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from material_reduce_report import analyse, summarize


def reject(function):
    try:
        function()
    except ValueError:
        return
    raise RuntimeError("invalid evidence accepted")


def clocks():
    # Known arrival skew 30 ns, mean lead 15 ns, final phase 5 ns.
    def trial(incompatible):
        events, ranks = [], []
        for p in range(4):
            a = 10*p
            steps = [(a+100*i, a+100*i+1, a+100*i+4, 100*i+39) for i in range(48)]
            if incompatible and p == 0:
                steps[0] = (0, 1, 4, 33)
            events.append(steps)
            ranks.append(dict(halo=48e-9, compute=144e-9, seconds=1., checkpoint=0.,
                              reduce=sum(d-c for a, b, c, d in steps)*1e-9))
        return analyse(ranks, events, False)
    result = trial(False)
    if (abs(result["lead_pct"]-75) > 1e-9 or result["work_gap_us"] != 0
            or result["start_gap_us"] != .03):
        raise RuntimeError("synthetic skew decomposition")
    reject(lambda: trial(True))


def test(data):
    clocks()
    for key, result in summarize(data).items():
        if (data/(key+".csv")).read_bytes() != result.encode():
            raise RuntimeError("archived summary mismatch")
    with TemporaryDirectory() as temp:
        out = Path(temp)
        for filename in ("steps.csv.gz", "environment.txt", "load.csv", "samples.csv", "ranks.csv",
                         "scale.csv", "interface.csv", "balance.csv"):
            copyfile(data/filename, out/filename)
        for filename, field, value in (
                ("load.csv", "cpu0", "-1"), ("samples.csv", "max_previous", "nan"),
                ("samples.csv", "dt", "0.1"), ("samples.csv", "halo", "1"),
                ("ranks.csv", "reduce", "0"), ("ranks.csv", "rank", "1"),
                ("steps.csv.gz", "ready_ns", "0"), ("scale.csv", "max_region", "1.5"),
                ("interface.csv", "csv_identical", "0"), ("balance.csv", "max_slab", "nan")):
            source, dest = data/filename, out/filename
            opener = gzip.open if filename.endswith(".gz") else open
            with opener(source, "rt", newline="") as f, opener(dest, "wt", newline="") as g:
                reader = csv.DictReader(f)
                writer = csv.DictWriter(g, fieldnames=reader.fieldnames)
                writer.writeheader()
                first = next(reader)
                first[field] = value
                writer.writerow(first)
                if opener is not gzip.open:
                    writer.writerows(reader)
            reject(lambda: summarize(out))
            copyfile(source, dest)


if __name__ == "__main__":
    test(ROOT/"evidence/material-reduce")
