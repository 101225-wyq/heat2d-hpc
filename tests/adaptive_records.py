"""Verify adaptive traces, timing order, both time layers and negative controls."""
import csv
from itertools import permutations
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"evidence/hybrid-adaptive"
sys.path.insert(0, str(ROOT/"scripts"))
import adaptive_report as report


class AdaptiveRecords(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, "-B", ROOT/"scripts/adaptive_report.py",
                            DATA, tmp], check=True)
            for f in ("summary.csv", "effects.csv"):
                self.assertEqual((Path(tmp)/f).read_bytes(), (DATA/f).read_bytes())

    def test_probe_summary(self):
        self.assertEqual(report.sensitivity(DATA),
                         "epochs=112 strategy_changes=14 rank_probes=400 at_cap=120 "
                         "applied_nonzero=234 changed_without_mpi=342")

    def test_pairs(self):
        with (DATA/"timings.csv").open() as f:
            raw = list(csv.DictReader(f))
        summary, effects = report.summarize(DATA)
        self.assertEqual((len(raw), len(summary), len(effects)), (512, 16, 48))
        for group in summary:
            key = tuple(group[:6])
            block = [r for r in raw if tuple(r[k] for k in report.KEY) == tuple(map(str, key))]
            rounds = [[r["mode"] for r in block if r["repeat"] == str(i)] for i in range(1, 9)]
            for col in zip(*rounds, strict=True):
                self.assertCountEqual(col, list(report.MODES)*2)
            self.assertCountEqual([pair for row in rounds for pair in zip(row, row[1:])],
                                  list(permutations(report.MODES, 2))*2)
            times = {m: [float(r["seconds"]) for r in block if r["mode"] == m] for m in report.MODES}
            for e in effects:
                if tuple(e[:6]) == key:
                    ratios = [a/b for a,b in zip(times[e[6]], times["adaptive"])]
                    self.assertEqual((e[8], e[-1]), (median(ratios), sum(v>1 for v in ratios)))

    def test_reject(self):
        names = ("timings.csv", "decisions.csv")
        for idx, changes in enumerate([
            [("current_diff", "nan"), ("previous_diff", "1e-4"), ("position", "2"),
             ("seconds", "0"), ("mode", "adaptive"), ("missing", "")],
            [("epoch", "2"), ("rank", "1"), ("choice", "9"), ("shift", "999"),
             ("prefix", "1"), ("base_s", "0"), ("primary", "inf"),
             ("reverse_s", "1"), ("duplicate", ""), ("missing", "")]]):
            with tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp)
                (folder/names[1-idx]).symlink_to(DATA/names[1-idx])
                with (DATA/names[idx]).open() as f:
                    header, *source = csv.reader(f)
                for key, bad in changes:
                    with self.subTest(key=key):
                        rows = source.copy()
                        if key == "missing":
                            rows.pop()
                        elif key == "duplicate":
                            rows.append(rows[-1])
                        else:
                            rows[0] = rows[0].copy()
                            rows[0][header.index(key)] = bad
                        report.save(folder/names[idx], header, rows)
                        with self.assertRaises(ValueError):
                            report.summarize(folder)


if __name__ == "__main__":
    unittest.main()
