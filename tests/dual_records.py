"""Replay paired 8-way comparisons and verify independent conditioning and reflection data."""
from math import isclose
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from direction_report import CASES, DUAL_METHODS, DUAL_SCHEDULE, METHODS, read, summarize, table

DATA = ROOT/"evidence"/"dual"


class DualRecords(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.samples = read(DATA/"samples.csv")
        cls.history = read(DATA/"history.csv")

    def test_order(self):
        for position in zip(*DUAL_SCHEDULE):
            self.assertEqual(set(position), set(range(8)))
        pairs = [(a, b) for row in DUAL_SCHEDULE for a, b in zip(row, row[1:])]
        self.assertEqual(len(set(pairs)), 56)
        self.assertTrue(all(a != b for a, b in pairs))

    def test_replay(self):
        rows = summarize(self.samples, self.history, dual=True)
        self.assertEqual(table(rows), (DATA/"summary.csv").read_text())
        for r in rows:
            self.assertEqual(r["rounds"], 16)
            self.assertIn(r["best_line"], ("line-x", "line-y"))
            if r["method"] == r["best_line"]:
                self.assertEqual((r["speedup_line"], r["wins_line"]), (1, 0))

    def test_reject(self):
        for key, bad in (("rtol", "1e-11"), ("iterations", "1"), ("global", "1e-12"),
                         ("cumulative", "1e-11"), ("spectral_delta", "1e-9"),
                         ("error", "nan"), ("method", "line-y"), ("cpu", "-1")):
            rows = [{**r, key: bad} if r["method"] == "line-xyx" else r for r in self.samples]
            with self.subTest(key=key), self.assertRaises(ValueError):
                summarize(rows, self.history, dual=True)
        with self.assertRaises(ValueError):
            summarize(self.samples, self.history[:-1], dual=True)
        with self.assertRaises(ValueError):
            summarize(self.samples[1:], self.history, dual=True)

    def test_spectrum(self):
        values = {}
        for r in read(DATA/"spectrum.csv"):
            key = (*(int(r[k]) for k in ("nx", "ny", "rx", "ry")), r["method"])
            self.assertNotIn(key, values)
            lo, hi, k = (float(r[name]) for name in ("smallest", "largest", "condition"))
            self.assertTrue(0 < lo <= hi and isclose(hi/lo, k))
            values[key] = k
        self.assertEqual(set(values), {(*g, m) for g in CASES if g[0] == 24 for m in DUAL_METHODS})
        swap = {"line-x": "line-y", "line-y": "line-x", "line-xyx": "line-yxy", "line-yxy": "line-xyx"}
        for (nx, ny, x, y, m), k in values.items():
            self.assertTrue(isclose(k, values[ny, nx, y, x, swap.get(m, m)], rel_tol=1e-9))
        # This time factor the inverse action. H110 factored the preconditioner itself.
        prior = read(DATA.parent/"direction"/"spectrum.csv")
        for r in prior:
            self.assertIn(r["method"], METHODS)
            key = (24, 24, int(r["rx"]), int(r["ry"]), r["method"])
            self.assertTrue(isclose(values[key], float(r["condition"]), rel_tol=1e-9))

    def test_mixed_balance(self):
        seen = set()
        for r in read(DATA/"balance.csv"):
            key = r["method"], r["case"]
            self.assertNotIn(key, seen)
            seen.add(key)
            self.assertEqual(int(r["steps"]), 200)
            for name in ("max_node", "max_region", "max_step"):
                self.assertTrue(0 <= float(r[name]) < 1e-12)
            self.assertTrue(0 <= float(r["max_cumulative"]) < 1e-11)
        self.assertEqual(seen, {(m, c) for m in DUAL_METHODS
                                for c in ("insulated", "insulated_with_source", "NRRN", "DRNR", "DNDR")})

    def test_alignment(self):
        seen = set()
        for r in read(DATA/"alignment.csv"):
            key = (int(r["n"]), r["variant"], r["method"])
            self.assertNotIn(key, seen)
            seen.add(key)
            self.assertTrue(0 < int(r["iterations"]) <= 32*2000)
            self.assertTrue(0 <= float(r["error"]) < .003 and 0 <= float(r["residual"]) <= 1e-13)
            for name in ("node", "region", "global_peak"):
                self.assertTrue(0 <= float(r[name]) < 1e-12)
            self.assertTrue(0 <= float(r["cumulative"]) < 1e-11)
            self.assertTrue(0 <= float(r["reflection_delta"]) < 1e-9)
        self.assertEqual(seen, {(n, v, m) for n in (24, 48) for v in ("original", "reflected")
                                for m in DUAL_METHODS})


if __name__ == "__main__":
    unittest.main()
