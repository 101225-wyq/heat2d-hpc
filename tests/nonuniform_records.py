"""Offline checks for the matched nonuniform campaign. Never launch solvers."""
import csv
import math
from itertools import permutations
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import nonuniform_report as report
from nonuniform_run import plan

DATA = ROOT/"evidence"/"nonuniform-scale"
LOAD = "batch block slot backend variant attempt mean_busy peak_busy".split()


def launches():
    for batch, block, order, sizes in plan():
        for slot, case in enumerate(order, 1):
            yield [str(batch), str(block), str(slot), *case], sizes


def check_load(path):
    with path.open(newline="") as f:
        rows = csv.reader(f, strict=True)
        if next(rows, None) != LOAD:
            raise ValueError("unexpected load header")
        for row, (expected, _) in zip(rows, launches(), strict=True):
            if row[:5] != expected or len(row) != len(LOAD):
                raise ValueError("load monitor does not match launch plan")
            attempt, avg, peak = int(row[5]), float(row[6]), float(row[7])
            # Four nonnegative CPU fractions imply peak <= 4 * average.
            if not (1 <= attempt <= 30 and 0 <= avg <= .05
                    and avg <= peak <= .25 and peak <= 4*avg + 1e-14):
                raise ValueError("invalid idle window")


class NonuniformRecords(unittest.TestCase):
    def test_balanced_campaign(self):
        self.assertEqual(len(report.read(DATA/"samples.csv")), 1536)
        for batch in (1, 2):
            orders = [order for b, _, order, _ in plan() if b == batch]
            self.assertEqual(len(orders), 8)
            for order in orders:
                self.assertCountEqual(order, report.CASES)
            for column in zip(*orders, strict=True):
                self.assertCountEqual(column, report.CASES)
            self.assertCountEqual([(a, b) for row in orders for a, b in zip(row, row[1:])],
                                  permutations(report.CASES, 2))
        # Check actual row order, including alternating size order and a
        # separate fourth solve with probes. Compare against the seeded plan.
        with (DATA/"samples.csv").open(newline="") as f:
            rows = csv.reader(f)
            self.assertEqual(next(rows), report.FIELDS)
            for launch, sizes in launches():
                for n in sizes:
                    for trial, probe in (("1", "0"), ("2", "0"), ("3", "0"), ("1", "1")):
                        self.assertEqual(next(rows)[:9], [*launch[:3], trial, probe,
                                                         *launch[3:], str(n), "96"])
            self.assertIsNone(next(rows, None))

    def test_load(self):
        check_load(DATA/"load.csv")
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"load.csv"
            with (DATA/"load.csv").open(newline="") as f:
                rows = list(csv.reader(f))
            for i, value in ((2, "2"), (5, "0"), (5, "31"), (6, "0.06"), (6, "nan"),
                             (7, "0.26"), (7, "-1")):
                bad = rows[1].copy()
                bad[i] = value
                with path.open("w", newline="") as f:
                    csv.writer(f).writerows([rows[0], bad, *rows[2:]])
                with self.subTest(i=i, value=value), self.assertRaises(ValueError):
                    check_load(path)
            with path.open("w", newline="") as f:
                csv.writer(f).writerows(rows[:-1])
            with self.assertRaises(ValueError):
                check_load(path)

    def test_invalid_samples(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"samples.csv"
            with (DATA/"samples.csv").open(newline="") as f:
                rows = list(csv.reader(f))

            def reject(values):
                with path.open("w", newline="") as f:
                    csv.writer(f).writerows(values)
                with self.assertRaises(ValueError):
                    report.read(path)

            reject(rows[:-1])
            reject([*rows, rows[1]])
            for label, value in (("seconds", "nan"), ("seconds", "0"), ("previous", "inf"),
                                 ("current", "2e-12"), ("steps", "95"), ("slot", "2"),
                                 ("trial", "2"), ("profile", "1"), ("setup", "0.01")):
                with self.subTest(label=label, value=value):
                    bad = rows[1].copy()
                    bad[rows[0].index(label)] = value
                    reject([rows[0], bad, *rows[2:]])
            # Keep row counts and slot uniqueness in each block but disturb
            # per-batch balance by exchanging two slots in just one block.
            for r in rows[1:]:
                if r[:2] == ["1", "1"] and r[2] in ("1", "2"):
                    r[2] = str(3-int(r[2]))
            reject(rows)

    def test_heat_and_calls(self):
        with (DATA/"heat.csv").open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertCountEqual([(r["variant"], int(r["n"])) for r in rows],
                              [(v, n) for v in ("base", "packed", "batch", "both")
                               for n in report.SIZES])
        for r in rows:
            self.assertEqual(int(r["sendrecv"]), 2*report.STEPS)
            self.assertEqual(int(r["guards"]), 1 if r["variant"] in ("batch", "both") else report.STEPS)
            for key in ("dt", "abs_cut_heat"):
                self.assertTrue(math.isfinite(float(r[key])) and float(r[key]) > 0)
            for key in ("current", "previous", "node", "slab", "step", "cumulative"):
                self.assertTrue(0 <= float(r[key]) < (1e-11 if key == "cumulative" else 1e-12))

    def test_statistics(self):
        # Sorted pooled times 1..6. P90 is halfway between 5 and 6.
        times = {0: [6, 2, 4], 1: [3, 1, 5]}
        self.assertEqual(report.stats(times, [0, 1]), (3.5, 5.5))
        groups = {case: times for case in report.CASES}
        groups["serial", "packed"] = {i: [t/2 for t in values] for i, values in times.items()}
        groups["omp", "packed"] = {i: [2*t for t in values] for i, values in times.items()}
        self.assertEqual(list(report.estimates(groups, [0, 1]))[:4], [50, 50, -100, -100])

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            shutil.copyfile(DATA/"samples.csv", directory/"samples.csv")
            report.report(directory)
            for name in ("summary.csv", "effects.csv", "phases.csv"):
                with self.subTest(name=name):
                    self.assertEqual((directory/name).read_bytes(), (DATA/name).read_bytes())


if __name__ == "__main__":
    unittest.main()
