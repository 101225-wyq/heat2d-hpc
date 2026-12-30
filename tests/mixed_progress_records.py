"""Offline checks of mode ordering, held-out selection and MPI_Test budgets."""
import csv
from collections import Counter
from itertools import permutations
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from mixed_progress_run import CASES, modes, plan, select
from mixed_progress_report import load, report

DATA = ROOT/"evidence"/"mixed-progress"
SCREEN = DATA/"scan"/"summary.csv"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class ProgressRecords(unittest.TestCase):
    def test_order(self):
        for small, large, repeat in ((0, 0, False), (*select(SCREEN), False), (*select(SCREEN), True)):
            for n, label in CASES:
                options = modes(n, small, large)
                size = len(options)
                positions, neighbors, firsts, slots = (Counter() for _ in range(4))
                for block, first, cases in plan(small, large, repeat):
                    rows = [row for row in cases if row[2:4] == (n, label)]
                    order = [r[-1] for r in rows]
                    self.assertCountEqual(order, options)
                    self.assertEqual([r[1] for r in rows], list(range(1, size+1)))
                    positions.update(enumerate(order))
                    neighbors.update(zip(order, order[1:]))
                    firsts[tuple(order), first] += 1
                    slots[rows[0][0]] += 1
                blocks = 36 if small else 24
                self.assertEqual(len(positions), size*size)
                self.assertEqual(set(positions.values()), {blocks//size})
                self.assertEqual(set(neighbors), set(permutations(options, 2)))
                self.assertEqual(set(neighbors.values()), {blocks//size})
                self.assertEqual(set(firsts.values()), {blocks//12})
                if small and not repeat:
                    # Preserve and audit the original run's slight slot imbalance.
                    self.assertEqual(sorted(slots.values()), [8, 9, 9, 10])
                else:
                    self.assertEqual(sorted(slots.values()), [blocks//4]*4)

    def test_replay(self):
        for directory, screen, size in (("scan", None, 24), ("confirm", SCREEN, 12),
                                        ("repeat", SCREEN, 12)):
            src = DATA/directory
            with TemporaryDirectory() as tmp:
                out = Path(tmp)
                report(src, out, screen, repeat=directory == "repeat")
                files = ["summary.csv", "batches.csv"]
                if screen:
                    files.append("robustness.csv")
                for file in files:
                    for a, b in zip(read(src/file), read(out/file), strict=True):
                        self.assertEqual(a.keys(), b.keys())
                        for key in a:
                            if a[key] != b[key]:
                                self.assertAlmostEqual(float(a[key]), float(b[key]), places=10)
                self.assertEqual(len(read(out/"summary.csv")), size)
                raw = read(src/"records.csv")
                for result in read(out/"summary.csv"):
                    ms = sorted(float(r["advance_s"])*1000 for r in raw
                                if all(r[k] == result[k] for k in ("N", "layout", "mode")))
                    self.assertAlmostEqual(median(ms), float(result["median_ms"]))
                    p90 = .3*ms[20]+.7*ms[21] if directory == "scan" else (ms[31]+ms[32])/2
                    self.assertAlmostEqual(p90, float(result["p90_ms"]))

    def test_locked(self):
        with self.assertRaises(ValueError):
            load(DATA/"confirm", SCREEN, repeat=True)
        with self.assertRaises(ValueError):
            load(DATA/"repeat", SCREEN)
        with self.assertRaises(ValueError):
            load(DATA/"confirm")
        with self.assertRaises(ValueError):
            load(DATA/"scan", SCREEN)

    def test_reject(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            src = DATA/"scan"
            for name in ("design.csv", "jobs.csv", "records.csv", "workers.csv"):
                (out/name).write_bytes((src/name).read_bytes())
            for name, mode, key, value in (
                    ("workers", "poll1", "test_calls", "0"),
                    ("workers", "poll4", "test_done", "9999"),
                    ("workers", "poll16", "test_sweeps", "9999"),
                    ("workers", "poll64", "test_calls", "1"),
                    ("workers", "poll4", "test_s", "0"),
                    ("workers", "overlap", "test_s", "1e-6"),
                    ("workers", "blocking", "rank", "2"),
                    ("records", "poll1", "mode", "poll4"),
                    ("records", "overlap", "max_previous", "1e-3"),
                    ("records", "poll16", "profile_current", "nan"),
                    ("records", "blocking", "advance_s", "0"),
                    ("records", "blocking", "position", "4")):
                path = out/(name+".csv")
                rows = read(src/path.name)
                row = next(r for r in rows if r["N"] == "256" and r["mode"] == mode)
                row[key] = value
                with path.open("w", newline="") as f:
                    writer = csv.DictWriter(f, fieldnames=rows[0])
                    writer.writeheader()
                    writer.writerows(rows)
                with self.subTest(mode=mode, key=key), self.assertRaises(ValueError):
                    load(out)
                path.write_bytes((src/path.name).read_bytes())


if __name__ == "__main__":
    unittest.main()
