"""Replay the ABBA and legacy selectors, including the retained row split."""
import csv
from itertools import permutations
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"evidence/hybrid-selection"
sys.path.insert(0, str(ROOT/"scripts"))
import selection_report as report


class SelectionRecords(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as folder:
            subprocess.run([sys.executable, "-B", ROOT/"scripts/selection_report.py",
                            DATA, folder], check=True)
            for name in ("summary.csv", "effects.csv", "costs.csv"):
                self.assertEqual((Path(folder)/name).read_bytes(), (DATA/name).read_bytes())

    def test_balanced_trials_and_costs(self):
        with (DATA/"timings.csv").open() as f:
            raw = [r for r in csv.DictReader(f) if r["phase"] == "time"]
        summary, effects, costs = report.summarize(DATA)
        self.assertEqual((len(raw),len(summary),len(effects),len(costs)), (640,20,120,60))
        for s in summary:
            key = tuple(map(str, s[:6]))
            block = [r for r in raw if tuple(r[k] for k in report.KEY) == key]
            rounds = [[r["mode"] for r in block if r["repeat"] == str(i)] for i in range(1,9)]
            for column in zip(*rounds, strict=True):
                self.assertCountEqual(column, list(report.MODES)*2)
            self.assertCountEqual([p for row in rounds for p in zip(row,row[1:])],
                                  list(permutations(report.MODES,2))*2)
            times = [[float(r["seconds"]) for r in block if r["mode"] == m] for m in report.MODES]
            self.assertEqual(s[6:10], tuple(1000*median(t) for t in times))
            self.assertEqual(s[10], sum(x>y for x,y in zip(times[1],times[3])))
            self.assertEqual(s[11], sum(x>y for x,y in zip(times[0],times[3])))
        for c in costs:
            if c[6] == "adaptive" and c[7]:
                self.assertEqual(c[7], c[9])
                self.assertLessEqual(c[8], 12*c[7])
                self.assertGreater(c[-1], 0)

    def test_reject(self):
        with (DATA/"decisions.csv").open() as f:
            header, *source = csv.reader(f)
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp/"timings.csv").symlink_to(DATA/"timings.csv")
            for mode, field, bad in [
                ("adaptive", "prefix", "11"), ("adaptive", "a2", "nan"),
                ("adaptive", "reductions", "10"), ("adaptive", "choice", "7"),
                ("adaptive", "shift", "999"), ("adaptive", "reduction_s", "0.1"),
                ("expanded", "combined_s", "0"), ("legacy", "combined_s", "1"),
                ("legacy", "epoch", "2"), ("legacy", "rank", "1"),
                ("adaptive", "missing", ""), ("legacy", "extra", "")]:
                with self.subTest(field=field, mode=mode):
                    rows = source.copy()
                    if field == "missing":
                        rows.pop()
                    elif field == "extra":
                        rows.append(rows[-1])
                    else:
                        idx = next(i for i,r in enumerate(rows) if r[header.index("mode")] == mode)
                        rows[idx] = rows[idx].copy()
                        rows[idx][header.index(field)] = bad
                    report.save(tmp/"decisions.csv", header, rows)
                    with self.assertRaises(ValueError):
                        report.summarize(tmp)


if __name__ == "__main__":
    unittest.main()
