"""Independent checks of the four-rank trace and non-overlapping late bounds."""
import csv
import gzip
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_wave_report as wave
from mixed_wave_run import design, plain_plan

DATA = ROOT/"evidence"/"mixed-wave"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class WaveTests(unittest.TestCase):
    def test_design(self):
        for repeat in (False, True):
            jobs = list(design(repeat))
            self.assertEqual(len(jobs), 48)
            for start in range(0, 48, 4):
                self.assertEqual(len({(first, modes[0]) for _, first, modes in jobs[start:start+4]}), 4)
                for _, _, seq in jobs[start:start+4]:
                    self.assertEqual(seq, seq[::-1])
                    self.assertCountEqual(seq, ("direct", "direct-compact")*2)
        for job, seq in plain_plan():
            self.assertEqual(seq.count("direct"), 4)
            self.assertNotEqual(seq[0], seq[1])
            self.assertEqual(seq[4:], (seq[1], seq[0], seq[0], seq[1]))

    def test_chain_and_cutoff(self):
        # Inject a synthetic delay in a tiny schedule. At rank 2 in the
        # next step the wait must already be active at the original delay.
        def event(begin, ready):
            return wave.Event(begin, begin, ready, ready+5000, ready+5100, ready+5200,
                              ready+5300, ready+5400, 0, begin, ready, ready+5400)
        a = event(0, 50000)
        steps = [[event(40000, 50000), event(1000, 20000), event(0, 25000), a],
                 [a, event(41000, 45000), event(31000, 39000), a],
                 [a, a, event(50000, 51000), event(32000, 39500)]]
        self.assertIn((0, 0, 1, [20000, 1000]), list(wave.links(steps)))
        self.assertIn((0, 0, 1, [20000, 1000, 500]), list(wave.links(steps, 500)))
        # A new wait after the original sender started is not strict propagation.
        steps[1][2] = event(31000, 40001)
        self.assertIn((0, 0, 1, [20000]), list(wave.links(steps)))
        # No second charge to rank 1 when both of its neighbors were late.
        steps[0][2] = event(43000, 46000)
        self.assertEqual([(s, a, b) for s, a, b, _ in wave.links(steps) if s==0 and b==1],
                         [(0, 2, 1)])

    def test_controls(self):
        p = list(wave.pulses(wave.load(DATA/"control", control=True)))
        self.assertEqual(len(p), 8)
        for job, src, step, marker, *gaps, hops in p:
            self.assertIn((src, step), ((0, 24), (3, 64)))
            self.assertGreaterEqual(marker, 120)
            self.assertEqual(hops, 3)
            self.assertGreaterEqual(min(gaps), 1)

    def test_bad_clock(self):
        with gzip.open(DATA/"control"/"steps.csv.gz", "rt") as f:
            raw = list(csv.reader(f))[1:385]
        first = read(DATA/"control"/"records.csv")[0]
        record = dict(job=1, slot=1, mode="direct", profile_s=float(first["profile_s"]))
        wave.read_steps(iter(raw), record)
        for k, column, bad in ((0, "step", "0"), (0, "posted_ns", "-1"),
                               (0, "peer_leave_ns", "0"), (4, "begin_ns", "0"),
                               (0, "test_ns", "999999999")):
            with self.assertRaises(ValueError):
                copy = [r.copy() for r in raw]
                copy[k][wave.EVENTS.index(column)] = bad
                wave.read_steps(iter(copy), record)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            wave.report(DATA, out)
            seen = list(out.rglob("*.csv"))
            self.assertEqual(len(seen), 15)
            for f in seen:
                a, b = read(f), read(DATA/f.relative_to(out))
                self.assertEqual(len(a), len(b))
                for row, saved in zip(a, b, strict=True):
                    self.assertEqual(row.keys(), saved.keys())
                    for k in row:
                        if row[k] != saved[k]:
                            self.assertAlmostEqual(float(row[k]), float(saved[k]), places=8)
        for phase in ("first", "repeat", "plain"):
            p = DATA/phase
            raw = read(p/"records.csv")
            for summary in read(p/"summary.csv"):
                m = summary["mode"]
                group = [r for r in raw if r["mode"]==m]
                t = sorted(float(r["advance_s"])*1000 for r in group)
                self.assertEqual(len(t), 256 if phase=="plain" else 96)
                self.assertAlmostEqual(median(t), float(summary["median_ms"]))
                self.assertAlmostEqual((t[-11]+t[-10])/2 if len(t)==96 else (t[229]+t[230])/2,
                                       float(summary["p90_ms"]))
                if phase=="plain":
                    continue
                solves = [r for r in read(p/"solves.csv") if r["mode"]==m]
                windows = [r for r in read(p/"windows.csv") if r["mode"]==m]
                self.assertEqual(len(solves), 96)
                self.assertEqual(len(windows), 12*96)
                for i, solve in enumerate(solves):
                    segment = windows[12*i:12*i+12]
                    for key in wave.TOTALS:
                        self.assertAlmostEqual(sum(float(r[key]) for r in segment), float(solve[key]))

    def test_late_time(self):
        for phase in ("first", "repeat"):
            p = DATA/phase
            totals = {m: [0, 0] for m in wave.MODES}
            with gzip.open(p/"steps.csv.gz", "rt") as f:
                it = csv.DictReader(f)
                for _ in range(192*96):
                    t = [next(it) for _ in range(4)]
                    for rank, e in enumerate(t):
                        # Latest of the two real neighbors, counted once.
                        gap = max(int(j["begin_ns"]) for j in t if abs(int(j["rank"])-rank)==1)
                        gap -= int(e["ready_ns"])
                        if gap >= 1000:
                            totals[e["mode"]][0] += 1
                            totals[e["mode"]][1] += gap
            for m, (count, total) in totals.items():
                links = [r for r in read(p/"links.csv") if r["group"]=="all" and r["mode"]==m]
                self.assertEqual(sum(int(r["one"]) for r in links), count)
                self.assertAlmostEqual(sum(float(r["late_us"]) for r in links), total/1000)


if __name__ == "__main__":
    unittest.main()
