"""Test the evidence readers offline, without plotting or running timed code."""
import csv
from pathlib import Path
import shutil
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "scripts"))
from cache_report import load
from check_records import compare, counters


def reject(directory, file, check, column, value):
    path = directory / file
    original = path.read_bytes()
    with path.open() as f:
        table = list(csv.reader(f))
    if column is None:
        table.pop()
    else:
        table[1][table[0].index(column)] = value
    with path.open("w", newline="") as f:
        csv.writer(f).writerows(table)
    try:
        check(directory)
    except ValueError:
        pass
    else:
        raise RuntimeError(f"accepted corrupt {file} column {column}")
    finally:
        path.write_bytes(original)


def check_counters(directory):
    counters(directory / "counters.csv", (1024, 2048), 4)


with tempfile.TemporaryDirectory() as tmp:
    sample = Path(tmp) / "sample"
    shutil.copytree(root / "evidence/cache", sample)
    load(sample)
    compare(sample / "confirmation")
    check_counters(sample)
    counters(sample / "confirmation/counters.csv", (2048,), 8)
    reject(sample, "timing.csv", load, "seconds", "nan")
    reject(sample, "timing.csv", load, "max_abs_diff", "0.01")
    reject(sample, "timing.csv", load, None, None)
    reject(sample, "triad.csv", load, "logical_gbps", "0")
    reject(sample, "counters.csv", check_counters, "running_ns", "0")
    reject(sample / "confirmation", "omp.csv", compare, "position", "2")
