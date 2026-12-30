"""Replay the committed measurements and reject malformed two-layer records."""
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_parallel_report as replay
from mixed_parallel_run import plan

ARCHIVE = ROOT/"evidence"/"mixed-parallel"


class Records(unittest.TestCase):
    def test_archive(self):
        records = ARCHIVE/"records.csv"
        samples, workers, blocks = replay.read(records)
        self.assertEqual(workers, {"serial": 1, "openmp": 4, "mpi": 4})
        self.assertEqual(len(blocks), 12)
        with TemporaryDirectory() as output:
            replay.report(records, Path(output))
            with (Path(output)/"summary.csv").open() as fresh, (ARCHIVE/"summary.csv").open() as old:
                for a, b in zip(csv.DictReader(fresh), csv.DictReader(old), strict=True):
                    self.assertEqual(a.keys(), b.keys())
                    for key in a:
                        if key in ("backend", "layout"):
                            self.assertEqual(a[key], b[key])
                        else:
                            self.assertAlmostEqual(float(a[key]), float(b[key]), places=10)
        # Check that CPU-gate logs cover the same backend order as the samples.
        with (ARCHIVE/"load.csv").open() as log, records.open() as data:
            gates = iter(csv.DictReader(log))
            rows = iter(csv.DictReader(data))
            for block, order, cases in plan(len(blocks)):
                for pos, backend in enumerate(order, 1):
                    gate = next(gates)
                    identity = [str(block), str(pos), backend]
                    self.assertEqual([gate[x] for x in ("block", "position", "backend")], identity)
                    self.assertTrue(0 <= float(gate["mean_busy"]) <= .05)
                    self.assertTrue(0 <= float(gate["peak_busy"]) <= .25)
                    for case in cases:
                        row = next(rows)
                        self.assertEqual([row[x] for x in ("block", "position", "backend")], identity)
                        self.assertEqual(f"{row['N']}:{row['layout']}", case)
            self.assertIsNone(next(gates, None))
            self.assertIsNone(next(rows, None))
        self.assertEqual(len(samples), 24)

    def test_reject(self):
        with (ARCHIVE/"records.csv").open() as data:
            header, *rows = csv.reader(data)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"invalid.csv"
            def reject(bad):
                with path.open("w", newline="") as handle:
                    csv.writer(handle).writerows([header, *bad])
                with self.assertRaises(ValueError):
                    replay.read(path)
            reject(rows[:-1])
            reject(rows+[rows[0]])
            for name, value in (("seconds", "nan"), ("seconds", "0"), ("workers", "0"),
                                ("max_current", "1e-8"), ("max_previous", "inf"),
                                ("layout", "X"), ("position", "3")):
                bad = rows[0].copy()
                bad[header.index(name)] = value
                reject([bad, *rows[1:]])


if __name__ == "__main__":
    unittest.main()
