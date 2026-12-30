"""Replay archived wall benchmarks and reject inconsistent hits, clocks and timings."""
import csv
import gzip
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from material_wall_report import summarize as replay


def test(data, summarize=replay, extra=()):
    for name, text in summarize(data).items():
        if (data/(name+".csv")).read_bytes() != text.encode():
            raise RuntimeError("inconsistent wall summary")
    with TemporaryDirectory() as scratch:
        out = Path(scratch)
        for file in ("environment.txt", "load.csv", "samples.csv", "calls.csv.gz",
                     "scale.csv", "interface.csv", "balance.csv"):
            copyfile(data/file, out/file)
        for file, field, value, select in (
                ("calls.csv.gz", "hit", "1", {"probe": "1", "call": "1", "arm": "four-reuse"}),
                ("calls.csv.gz", "hit", "0", {"probe": "1", "arm": "four-reuse", "call": "2"}),
                ("calls.csv.gz", "boundary", "1e-8", {"probe": "1", "rank": "1"}),
                ("calls.csv.gz", "boundary", "0", {"probe": "1", "rank": "3"}),
                ("calls.csv.gz", "cpu", "nan", {"probe": "1"}),
                ("calls.csv.gz", "setup", "0.001", {"probe": "0"}),
                ("calls.csv.gz", "elapsed", "100", {}),
                ("load.csv", "cpu0", "-1", {}),
                ("samples.csv", "max_previous", "1", {}),
                ("samples.csv", "length", "13", {}),
                ("samples.csv", "seconds", "42", {}),
                ("scale.csv", "max_step", "1", {}),
                ("balance.csv", "max_slab", "nan", {}),
                ("interface.csv", "csv_identical", "0", {})) + extra:
            opener = gzip.open if file.endswith(".gz") else open
            with opener(data/file, "rt", newline="") as f:
                rows = list(csv.DictReader(f))
            match = next(r for r in rows if all(r[k] == v for k, v in select.items()))
            match[field] = value
            with opener(out/file, "wt", newline="", **({"compresslevel": 1} if opener is gzip.open else {})) as f:
                writer = csv.DictWriter(f, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
            try:
                summarize(out)
            except ValueError:
                pass
            else:
                raise RuntimeError(f"accepted bad {field}")
            copyfile(data/file, out/file)


if __name__ == "__main__":
    test(ROOT/"evidence/material-wall")
