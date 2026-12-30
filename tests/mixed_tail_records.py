"""Independent checks of paired orders, tail grouping, time accounting and replay."""
from collections import Counter
import csv
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from mixed_tail_run import LAYOUTS, MODES, plan, WORKERS
from mixed_tail_report import load, phases, report
from mixed_hybrid_report import read as numeric

DATA = ROOT/"evidence"/"mixed-tail"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class TailRecords(unittest.TestCase):
    def test_order(self):
        for repeat in (False, True):
            schedule = list(plan(repeat))
            self.assertEqual(len(schedule), 72)
            for layout in LAYOUTS:
                joint, adjacent, sequence = Counter(), Counter(), Counter()
                for block, first, cases in schedule:
                    self.assertEqual(len(cases), 12)
                    entries = [r for r in cases if r[2:4] == (256, layout)]
                    modes = [r[-1] for r in entries]
                    self.assertCountEqual(modes, MODES)
                    joint[tuple(modes), first, entries[0][0]] += 1
                    adjacent.update(zip(modes, modes[1:]))
                    sequence[(block-1)//6, tuple(modes)] += 1
                self.assertEqual(sorted(joint.values()), [3]*24)
                self.assertEqual(sorted(adjacent.values()), [12]*30)
                self.assertEqual(sorted(sequence.values()), [1]*72)

    def test_replay(self):
        for name in ("first", "repeat"):
            src = DATA/name
            with TemporaryDirectory() as tmp:
                out = Path(tmp)
                report(src, out, name == "repeat")
                for filename, expected in (("summary", 12), ("groups", 36),
                                           ("traces", 864), ("compare", 150)):
                    saved = read(src/(filename+".csv"))
                    self.assertEqual(len(saved), expected)
                    for a, b in zip(saved, read(out/(filename+".csv")), strict=True):
                        self.assertEqual(a.keys(), b.keys())
                        for column in a:
                            if a[column] != b[column]:
                                self.assertAlmostEqual(float(a[column]), float(b[column]), places=10)
                raw, workers, traces = [read(src/(s+".csv")) for s in ("records", "workers", "traces")]
                for row in read(out/"summary.csv"):
                    label, mode = row["layout"], row["mode"]

                    def matches(r):
                        return (r["layout"], r["mode"]) == (label, mode)

                    times, prof, mpi, recv, send, sync = [], {}, [], [], [], []
                    for i, r in enumerate(raw):
                        if not matches(r):
                            continue
                        times.append(float(r["advance_s"])*1000)
                        prof[int(r["block"])] = float(r["profile_s"])
                        w = workers[8*i:8*i+8]
                        mpi.append(1000*max(sum(float(t[k]) for k in ("post_s", "test_s", "wait_s"))
                                            for t in w))
                        recv.append(250*sum(float(t["recv_wait_s"]) for t in w))
                        send.append(250*sum(float(t["send_wait_s"]) for t in w))
                        sync.append(125*sum(float(t["halo_wait_s"])+float(t["step_wait_s"]) for t in w))
                    self.assertEqual(len(times), 72)
                    self.assertAlmostEqual(median(times), float(row["median_ms"]))
                    t = sorted(times)
                    self.assertAlmostEqual(.1*t[63]+.9*t[64], float(row["p90_ms"]))
                    for key, vals in (("mpi_ms", mpi), ("recv_ms", recv),
                                      ("send_ms", send), ("sync_ms", sync)):
                        self.assertAlmostEqual(median(vals), float(row[key]))
                    slow = [int(r["block"]) for r in traces if matches(r) and r["group"] == "upper_tail"]
                    self.assertEqual(slow, sorted(prof, key=prof.get)[-8:])

    def test_wrong_order(self):
        for name in ("first", "repeat"):
            with self.assertRaises(ValueError):
                load(DATA/name, name != "repeat")

    def test_reject(self):
        rows = numeric(DATA/"first"/"workers.csv", WORKERS)
        for mode, index, key, bad in (
                ("staged", 0, "send_wait_s", 0), ("staged", 2, "recv_wait_s", 0),
                ("recv", 0, "send_wait_s", 1e-6), ("direct", 3, "halo_wait_s", 1e-6),
                ("direct", 5, "edge_rows", 1), ("direct", 0, "cpu_s", 0),
                ("shift", 1, "independent_rows", 31), ("shift", 0, "test_sweeps", 97),
                ("poll", 1, "test_calls", 1), ("blocking", 0, "loop_s", 10)):
            w = [t.copy() for t in rows if t["mode"] == mode][:8]
            r = dict(mode=mode, steps=96, profile_s=1)
            phases(r, w)
            w[index][key] = bad
            with self.subTest(mode=mode, field=key), self.assertRaises(ValueError):
                phases(r, w)


if __name__ == "__main__":
    unittest.main()
