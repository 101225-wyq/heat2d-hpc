"""Selector tuning replay and failure cases, runnable without NumPy."""
from collections import Counter
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from tune_report import CASES, METHODS, OLD, NEW, ORDER, read, summarize, table

DATA = ROOT/"evidence"/"tune"


class Tuning(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.samples = read(DATA/"samples.csv")
        cls.history = read(DATA/"history.csv")

    def test_results(self):
        rows = list(summarize(self.samples, self.history))
        self.assertEqual(table(rows), (DATA/"summary.csv").read_text())
        self.assertEqual(len(rows), len(CASES)*len(METHODS))
        weak = {r["method"]: r for r in rows if r["layout"] == "weak-pair"}
        self.assertEqual(weak[OLD]["chosen"], "block-auto")
        self.assertEqual(weak[NEW]["chosen"], "block-var")
        self.assertLess(weak[NEW]["iterations"], weak[OLD]["iterations"])
        sweeps = {(int(r["rx"]), int(r["ry"])): r["chosen"] for r in rows
                  if r["layout"] == "triple" and r["method"] == NEW}
        self.assertEqual(sweeps, {(32, 16): "line-xyx", (16, 32): "line-yxy"})
        for r in rows:
            if r["method"] in (OLD, NEW):
                self.assertTrue(0 < r["decision_us"] <= r["selection_us"] <= r["selection_p90_us"])
                self.assertTrue(0 < r["selection_pct"] < 100)

    def test_order(self):
        for column in zip(*ORDER):
            self.assertEqual(Counter(column), {i: 2 for i in range(7)})
        neighbours = Counter((a, b) for row in ORDER for a, b in zip(row, row[1:]))
        self.assertEqual(neighbours, {(a, b): 2 for a in range(7) for b in range(7) if a != b})

    def test_heat(self):
        rows = read(DATA/"balance.csv")
        self.assertEqual(len(rows), 60)
        names = set(METHODS) | {"jacobi", "line-x", "line-y", "line-add", "block-xy"}
        self.assertEqual({(r["method"], r["case"]) for r in rows},
                         {(m, c) for m in names
                          for c in ("insulated", "insulated_with_source", "NRRN", "DRNR", "DNDR")})
        for r in rows:
            self.assertEqual(int(r["steps"]), 200)
            for k in ("max_node", "max_region", "max_step"):
                self.assertTrue(0 <= float(r[k]) < 1e-12)
            self.assertTrue(0 <= float(r["max_cumulative"]) < 1e-11)

    def test_reject(self):
        for policy in (OLD, NEW):
            for key, value in (("chosen", "line-xyx"), ("sweep_x", "5"), ("strong_y", "5"),
                               ("run_x", "9"), ("ry", "99"), ("selection_ns", "0"),
                               ("decision_ns", "999999999"), ("iterations", "0"),
                               ("node", "1e-12"), ("cumulative", "1e-11"),
                               ("rtol", ".001"), ("spectral_delta", "nan")):
                rows = [{**r, key: value} if r["method"] == policy else r for r in self.samples]
                with self.subTest(policy=policy, key=key), self.assertRaises(ValueError):
                    list(summarize(rows, self.history))
            hist = self.history.copy()
            i = next(i for i, r in enumerate(hist) if r["method"] == policy)
            hist[i] = {**hist[i], "residual": "0"}
            with self.assertRaises(ValueError):
                list(summarize(self.samples, hist))
        for rows in (self.samples[7:], self.samples[::-1],
                     [{**self.samples[0], "selection_ns": "1"}]+self.samples[1:]):
            with self.assertRaises(ValueError):
                list(summarize(rows, self.history))


if __name__ == "__main__":
    unittest.main()
