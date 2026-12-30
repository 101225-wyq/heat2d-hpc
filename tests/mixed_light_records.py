"""Independent checks of designs, aggregation, replay and malformed traces."""
from collections import Counter
import csv
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from mixed_light_report import counters, load, report
from mixed_light_run import CASES, MODES, plan

DATA = ROOT/"evidence"/"mixed-light"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class LightRecords(unittest.TestCase):
    def test_order(self):
        for repeat in (False, True):
            schedule = list(plan(repeat))
            self.assertEqual(len(schedule), 36)
            for n, label in CASES:
                positions, adjacent, slots, order = Counter(), Counter(), Counter(), Counter()
                for block, first, cases in schedule:
                    rows = [r for r in cases if r[2:4] == (n, label)]
                    self.assertEqual(len(rows), 6)
                    modes = [r[-1].split(":")[0] for r in rows]
                    self.assertCountEqual(modes, MODES)
                    slots[rows[0][0]] += 1
                    adjacent.update(zip(modes, modes[1:]))
                    positions.update((r[1], m, first) for r, m in zip(rows, modes))
                    order[(block-1)//6, tuple(modes)] += 1
                self.assertEqual(sorted(slots.values()), [9]*4)
                self.assertEqual(sorted(adjacent.values()), [6]*30)
                self.assertEqual(sorted(positions.values()), [3]*72)
                self.assertEqual(sorted(order.values()), [1]*36)

    def test_small_order(self):
        schedule = list(plan(small=True))
        self.assertEqual(len(schedule), 72)
        for n, label in CASES[:2]:
            joint, adjacent = Counter(), Counter()
            for block, first, cases in schedule:
                self.assertEqual(len(cases), 12)
                entries = [r for r in cases if r[2:4] == (n, label)]
                modes = [r[-1].split(":")[0] for r in entries]
                self.assertCountEqual(modes, MODES)
                joint[tuple(modes), first, entries[0][0]] += 1
                adjacent.update(zip(modes, modes[1:]))
            self.assertEqual(sorted(joint.values()), [3]*24)
            self.assertEqual(sorted(adjacent.values()), [12]*30)

    def test_replay(self):
        for name in ("first", "repeat", "small"):
            small = name == "small"
            src = DATA/name
            with TemporaryDirectory() as tmp:
                out = Path(tmp)
                report(src, out, name == "repeat", small)
                for filename, expected in (("summary", 12 if small else 24), ("batches", 144),
                                           ("compare", 90 if small else 180)):
                    saved = read(src/(filename+".csv"))
                    self.assertEqual(len(saved), expected)
                    for a, b in zip(saved, read(out/(filename+".csv")), strict=True):
                        self.assertEqual(a.keys(), b.keys())
                        for column in a:
                            if a[column] != b[column]:
                                self.assertAlmostEqual(float(a[column]), float(b[column]), places=10)
                records, workers = [read(src/(s+".csv")) for s in ("records", "workers")]
                for row in read(out/"summary.csv"):
                    n, label, mode = row["N"], row["layout"], row["mode"]
                    interval = (0 if mode in ("overlap", "blocking") else
                                16 if n == "256" else 1)
                    self.assertEqual(int(row["interval"]), interval)
                    raw = f"{mode}:{interval}" if interval else mode
                    times, mpi = [], []
                    for i, r in enumerate(records):
                        if (r["N"], r["layout"], r["mode"]) != (n, label, raw):
                            continue
                        times.append(float(r["advance_s"])*1000)
                        mpi.append(max(sum(float(w[k]) for k in ("post_s", "test_s", "wait_s"))
                                       for w in workers[8*i:8*i+8])*1000)
                    self.assertEqual(len(times), 72 if small else 36)
                    self.assertAlmostEqual(median(times), float(row["median_ms"]))
                    t = sorted(times)
                    p90 = .1*t[63]+.9*t[64] if small else (t[31]+t[32])/2
                    self.assertAlmostEqual(p90, float(row["p90_ms"]))
                    self.assertAlmostEqual(median(mpi), float(row["mpi_ms"]))
                    if mode == "limited":
                        self.assertEqual(float(row["calls"]), 1152)
                    if interval:
                        self.assertEqual(int(row["eligible"]), 576 if mode == "recv" else 1152)

    def test_campaign_id(self):
        for name in ("first", "repeat"):
            with self.assertRaises(ValueError):
                load(DATA/name, name != "repeat")

    def test_budgets(self):
        # A rank with two neighbors and one checkpoint in the small case.
        for mode, calls, done in (("limited", 384, 384), ("recv", 192, 192),
                                  ("some", 96, 384), ("poll", 384, 384)):
            r = dict(steps=96, mode=mode+":16", N=256)
            w = dict(rank=1, thread=0, rows=32, test_calls=calls, test_done=done,
                     test_sweeps=96, test_s=.0001)
            counters(r, [w])
            self.assertEqual(r["done_pct"], 100)
            for field, value in (("test_sweeps", 97), ("test_done", done+1),
                                 ("test_calls", calls+1), ("test_s", 0), ("thread", 1)):
                with self.subTest(mode=mode, field=field), self.assertRaises(ValueError):
                    counters(r, [{**w, field: value}])
        # A second sweep at rank zero is feasible for poll but forbidden for limited.
        w = dict(rank=0, thread=0, rows=33, test_calls=193, test_done=90,
                 test_sweeps=97, test_s=.0001)
        counters(dict(steps=96, mode="poll:16", N=256), [w])
        for mode in ("limited:16", "overlap", "blocking"):
            with self.assertRaises(ValueError):
                counters(dict(steps=96, mode=mode, N=256), [w])


if __name__ == "__main__":
    unittest.main()
