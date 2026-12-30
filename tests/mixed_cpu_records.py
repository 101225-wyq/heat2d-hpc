"""Portable checks of Linux trace replay, including sampling blind spots."""
from collections import Counter
import csv
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_cpu_report as cpu
from mixed_cpu_run import design, LEVELS, WIDE

DATA = ROOT/"evidence"/"mixed-cpu"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class CpuTests(unittest.TestCase):
    def test_order(self):
        for phase in ("profile", "replica"):
            plan = list(design(phase))
            self.assertEqual(len(plan), 40)
            self.assertEqual(Counter(k for j, k, seq in plan), {k: 5 for k in range(8)})
            for base in range(0, 40, 10):
                rows = [seq for _, _, seq in plan[base:base+10]]
                cases = {(m, l) for m in WIDE for l in LEVELS}
                for position in zip(*rows, strict=True):
                    self.assertEqual(set(position), cases)
                self.assertEqual(Counter(pair for r in rows for pair in zip(r, r[1:])),
                                 {(a, b): 1 for a in cases for b in cases if a != b})

    def test_range(self):
        self.assertTrue(cpu.ranges(0, 0, [[0, 16], [16, 32], [32, 33]]))
        self.assertTrue(cpu.ranges(0, 0, [[0, 16], [16, 33]]))
        self.assertFalse(cpu.ranges(1, 0, [[1, 17], [18, 32]]))
        self.assertFalse(cpu.ranges(3, 1, [[32, 63]]))
        self.assertTrue(cpu.ranges(3, 1, [[32, 64]]))

    def test_overlap(self):
        key = ["1", "2", "direct", "sparse", "0", "1"]
        events = [key+list(map(str, (s+1, 33, 64, t, t+100, t+1100, t+1200, 900,
                                     800, 1500, 1200, 1200)))
                  for s in range(0, 96, 8) for t in [s*1000+1000]]
        pauses = [key+["900", "1050", "1"], key+["1800", "2400", "0"]]

        def replay(blocks, switches):
            return cpu.worker(iter(blocks), iter(switches), key, [2, 12, len(switches)],
                              1, 2, 0, "sparse", .001)

        data, counts = replay(events, pauses)
        self.assertEqual(counts, [2, 1, 1, 0, 1])
        self.assertEqual((data[0].off, data[0].preempt), (300, 0))
        with self.assertRaises(ValueError):
            replay(events, pauses[::-1])
        with self.assertRaises(ValueError):
            replay(events[:-1], pauses)
        with self.assertRaises(ValueError):
            replay(events[::-1], pauses)

    def test_classification(self):
        ref = cpu.REF(5000, 6000, 10000, 40000)
        s = cpu.Slice(1, 2, 0, 1, 1, 33, 64, 50000, 51000, 3000, 95000, 40000, 0, 0, 1)
        self.assertEqual(cpu.classify(s, ref), ("cycles", True))
        self.assertEqual(cpu.classify(s._replace(cycles=13000), ref), ("gap", True))
        self.assertEqual(cpu.classify(s._replace(off=35000, cpu=15000), ref), ("paused", False))
        self.assertEqual(cpu.classify(s._replace(margin=30000), ref), ("uncertain", False))
        self.assertEqual(cpu.classify(s._replace(valid=0), ref), ("uncertain", True))

    def test_control(self):
        rows = list(cpu.controls(DATA))
        self.assertEqual(len(rows), 16)
        for entry in rows:
            r = dict(zip(cpu.DETAIL+["pulse"], entry, strict=True))
            self.assertEqual(r["valid"], 1)
            if r["pulse"] == "sleep":
                self.assertEqual(r["kind"], "paused")
                self.assertGreater(r["off"], 100000)
            else:
                self.assertEqual(r["kind"], "cycles")
                self.assertGreater(r["ins"], r["ref_ins"]+1000000)

    def test_independent_timing(self):
        for phase in ("first", "repeat"):
            raw = read(DATA/phase/"records.csv")
            a, b = read(DATA/phase/"summary.csv")
            for row in (a, b):
                values = sorted(1e3*float(r["advance_s"]) for r in raw if r["mode"]==row["mode"])
                self.assertEqual(len(values), 256)
                self.assertAlmostEqual(median(values), float(row["median_ms"]))
                self.assertAlmostEqual((values[229]+values[230])/2, float(row["p90_ms"]))
            def by_job(m, j):
                return median(float(r["advance_s"]) for r in raw if r["mode"]==m and r["job"]==str(j))
            self.assertEqual(sum(by_job(b["mode"], j)<by_job(a["mode"], j) for j in range(1, 65)),
                             int(b["job_wins"]))

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            cpu.report(DATA, out)
            paths = list(out.rglob("*.csv"))
            self.assertEqual(len(paths), 8)
            for path in paths:
                saved = read(DATA/path.relative_to(out))
                rebuilt = read(path)
                self.assertEqual(len(saved), len(rebuilt))
                for a, b in zip(saved, rebuilt, strict=True):
                    self.assertEqual(a.keys(), b.keys())
                    for k, v in a.items():
                        if v != b[k]:
                            self.assertAlmostEqual(float(v), float(b[k]), places=8)
            for row in read(out/"spikes.csv"):
                self.assertEqual(int(row["spikes"]),
                                 sum(int(row[k]) for k in ("cycles","paused","gap","uncertain")))


if __name__ == "__main__":
    unittest.main()
