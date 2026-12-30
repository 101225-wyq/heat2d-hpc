"""Independent arithmetic checks, two known delay locations, full replay."""
import csv
import gzip
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_barrier_report as report
import mixed_wave_report as wave
from mixed_wave_run import BARRIER, design, plain_plan

DATA = ROOT/"evidence"/"mixed-barrier"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class BarrierTests(unittest.TestCase):
    def test_design(self):
        for repeat in (False, True):
            jobs = list(design(repeat, barrier=True))
            self.assertEqual(len(jobs), 48)
            for i in range(0, len(jobs), 4):
                self.assertEqual(len({(first, seq[0]) for _, first, seq in jobs[i:i+4]}), 4)
            for _, _, seq in jobs:
                self.assertEqual(seq, seq[::-1])
                self.assertCountEqual(seq, BARRIER*2)
        for _, seq in plain_plan(True):
            self.assertCountEqual(seq, BARRIER*4)
            self.assertEqual(seq, (seq[0], seq[1], seq[1], seq[0], seq[1], seq[0], seq[0], seq[1]))

    def test_gaps(self):
        e = wave.Event(0, 0, 10, 20, 20, 20, 40, 55, 0, 0, 50, 56)
        self.assertEqual(report.barrier(e), (10, 5, 1))
        with self.assertRaises(ValueError):
            report.barrier(e._replace(peer_leave_ns=49))
        def classify(prev, now, start):
            future = e._replace(begin_ns=start)
            return report.diagnose([[x]*4 for x in (prev, now, future)], 2, 0, 10)[:2]
        old = e._replace(leave_ns=50, peer_leave_ns=50)
        x = wave.Event(52, 52, 55, 56, 56, 57, 60, 87, 0, 72, 80, 88)
        self.assertEqual(classify(old, x, 88), ("other", "restart"))
        self.assertEqual(classify(old._replace(peer_leave_ns=70), x, 88), ("exit", "inherited_worker"))
        self.assertEqual(classify(old, x._replace(peer_begin_ns=52), 88), ("worker", "elapsed"))
        y = x._replace(peer_begin_ns=52, arrive_ns=80, peer_arrive_ns=60)
        self.assertEqual(classify(old, y, 88), ("primary", "elapsed"))
        self.assertEqual(classify(old, y._replace(leave_ns=120), 122), ("exit", "primary_exit"))
        self.assertEqual(classify(old, y._replace(peer_leave_ns=150), 88), ("primary", "elapsed"))
        self.assertEqual(classify(old, x, 140), ("other", "transition"))
        self.assertEqual(classify(old, x._replace(leave_ns=130, peer_leave_ns=131), 131),
                         ("other", "common"))
        self.assertEqual(report.diagnose([], 1, 0)[0], "initial")

    def test_controls(self):
        data = wave.load(DATA/"control", control=True, barrier=True)
        pulses = list(report.controls(data))
        self.assertEqual(len(pulses), 16)
        for i, row in enumerate(pulses):
            self.assertEqual((row[3], row[4], row[10], row[11]),
                             (3, 64, 66, "exit") if i % 2 else (0, 24, 25, "worker"))
            self.assertGreater(row[9] if i % 2 else row[7], 100000)
        # The second endpoint was already late in one archived control.
        self.assertEqual(sum(row[-1] == 3 for row in pulses), 15)
        with self.assertRaises(ValueError):
            wave.load(DATA/"control", control=True)

    def test_originals(self):
        for phase in ("first", "repeat"):
            src = DATA/phase
            starts = {(int(r["job"]), int(r["slot"])): r for r in read(src/"starts.csv")}
            count = 0
            with gzip.open(src/"steps.csv.gz", "rt", newline="") as f:
                it = csv.DictReader(f)
                for raw in read(src/"records.csv"):
                    rows = [[next(it) for _ in range(4)] for _ in range(96)]
                    for step in rows:
                        for row in step:
                            a, b, c, d = (int(row[k+"_ns"]) for k in
                                          ("arrive", "peer_arrive", "leave", "peer_leave"))
                            self.assertEqual(c-a+d-b, abs(a-b)+2*(min(c,d)-max(a,b))+abs(c-d))
                    # Three hops have to be waiting at one common time.
                    key = int(raw["job"]), int(raw["slot"])
                    def triples():
                        for j in range(94):
                            for rank, direction in ((0, 1), (3, -1)):
                                t = int(rows[j][rank]["begin_ns"])
                                gaps = [t-int(rows[j+k][rank+(k+1)*direction]["ready_ns"])
                                        for k in range(3)]
                                other = int(rows[j][rank+2*direction]["begin_ns"])
                                if min(gaps) >= 1000 and (t > other or t == other and rank == 0):
                                    yield j+1, rank, gaps
                    event = next(triples(), None)
                    if event is None:
                        self.assertNotIn(key, starts)
                        continue
                    count += 1
                    r = starts[key]
                    self.assertEqual((int(r["step"]), int(r["rank"])), event[:2])
                    self.assertEqual([int(r[k+"_ns"]) for k in ("first", "second", "third")], event[2])
                    if r["kind"] != "initial":
                        self.assertEqual(int(r["arrival_ns"]), sum(int(r[k+"_ns"]) for k in
                                                                  ("inherited", "restart", "elapsed")))
            self.assertEqual(count, len(starts))

    def test_phases(self):
        for phase in ("first", "repeat"):
            p = DATA/phase
            starts = {(r["job"], r["slot"]): r for r in read(p/"starts.csv")
                      if int(r["step"]) >= 3}
            for row in read(p/"phases.csv"):
                r = starts.pop((row["job"], row["slot"]))
                self.assertEqual(row["references"], "95")
                self.assertEqual(row["worker_ns"], r["worker_ns"])
                self.assertEqual(sum(int(row[k+"_ns"]) for k in report.PHASES[:-1]),
                                 int(r["primary_ns"]))
                for key in report.PHASES:
                    self.assertEqual(int(row[key+"_ns"])-float(row[key+"_median_ns"]),
                                     float(row[key+"_extra_ns"]))
            self.assertFalse(starts)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            report.report(DATA, out)
            paths = list(out.rglob("*.csv"))
            self.assertEqual(len(paths), 26)
            for path in paths:
                rebuilt, stored = read(path), read(DATA/path.relative_to(out))
                self.assertEqual(len(rebuilt), len(stored))
                for a, b in zip(rebuilt, stored, strict=True):
                    self.assertEqual(a.keys(), b.keys())
                    for k, v in a.items():
                        if v != b[k]:
                            self.assertAlmostEqual(float(v), float(b[k]), places=8)
            for phase in ("first", "repeat", "plain"):
                raw = read(DATA/phase/"records.csv")
                for summary in read(out/phase/"summary.csv"):
                    group = [r for r in raw if r["mode"]==summary["mode"]]
                    times = sorted(1000*float(r["advance_s"]) for r in group)
                    self.assertAlmostEqual(median(times), float(summary["median_ms"]))
                    i = 229 if phase=="plain" else 85
                    self.assertAlmostEqual((times[i]+times[i+1])/2, float(summary["p90_ms"]))
                    self.assertEqual(float(summary["max_error"]), 0)


if __name__ == "__main__":
    unittest.main()
