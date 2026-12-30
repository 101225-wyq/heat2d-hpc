"""Offline checks for the three-way mixed-boundary experiment."""
from collections import Counter
import csv
from itertools import product
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_overlap_report as replay
from mixed_overlap_run import CASES, ORDERS, plan

DATA = ROOT/"evidence"/"mixed-overlap"


class OverlapRecords(unittest.TestCase):
    def test_balance(self):
        orders = Counter()
        for block, first, cases in plan():
            self.assertEqual(len(cases), 18)
            for j in range(0, 18, 3):
                group = cases[j:j+3]
                slot, _, n, label, _ = group[0]
                self.assertEqual([x[:4] for x in group],
                                 [(j//3+1, k, n, label) for k in range(1, 4)])
                order = tuple(x[-1] for x in group)
                orders[(n, label), order, slot] += 1
                orders[(n, label), order, "first", first] += 1
                orders[(n, label), order, "batch", (block-1)//6] += 1
        for case, order in product(CASES, ORDERS):
            for b in range(6):
                self.assertEqual(orders[case, order, b+1], 1)
                self.assertEqual(orders[case, order, "batch", b], 1)
            for first in (0, 1):
                self.assertEqual(orders[case, order, "first", first], 3)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            replay.report(DATA, out)
            for name, count in [("summary.csv", 18), ("batches.csv", 108)]:
                with (DATA/name).open() as a, (out/name).open() as b:
                    left, right = list(csv.reader(a)), list(csv.reader(b))
                self.assertEqual(len(left), count+1)
                self.assertEqual(left[0], right[0])
                for x, y in zip(left[1:], right[1:], strict=True):
                    for s, t in zip(x, y, strict=True):
                        if s != t:
                            self.assertAlmostEqual(float(s), float(t), places=10)
            with (out/"summary.csv").open() as f:
                table = list(csv.DictReader(f))
            with (DATA/"records.csv").open() as f:
                source = list(csv.DictReader(f))
            for row in table:
                times = sorted(1000*float(r["advance_s"]) for r in source
                               if all(row[k] == r[k] for k in ("N", "layout", "mode")))
                self.assertEqual(len(times), 36)
                self.assertAlmostEqual(float(row["median_ms"]), median(times))
                self.assertAlmostEqual(float(row["p90_ms"]), (times[31]+times[32])/2)

    def test_reject(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in ("records", "workers", "jobs"):
                (out/(name+".csv")).write_bytes((DATA/(name+".csv")).read_bytes())
            for file, key, value in (
                    ("jobs", "attempt", "0"), ("jobs", "job_s", "0.001"),
                    ("records", "mode", "split"), ("records", "profile_first", "1"),
                    ("records", "max_previous", "nan"), ("records", "profile_current", "0.01"),
                    ("workers", "post_s", "0.001"), ("workers", "wait_s", "0"),
                    ("workers", "cpu", "2"), ("workers", "first", "1"),
                    ("workers", "mode", "overlap"), ("workers", "", "")):
                path = out/(file+".csv")
                original = path.read_bytes()
                with path.open() as src:
                    rows = list(csv.reader(src))
                if key:
                    rows[1][rows[0].index(key)] = value
                else:
                    rows.pop()
                with path.open("w", newline="") as f:
                    csv.writer(f).writerows(rows)
                with self.subTest(file=file, key=key), self.assertRaises(ValueError):
                    replay.load(out)
                path.write_bytes(original)


if __name__ == "__main__":
    unittest.main()
