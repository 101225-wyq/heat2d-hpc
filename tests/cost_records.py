"""Sweep-cost replay and failure cases, runnable without NumPy."""
from collections import Counter
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from cost_pairs import pairs
from cost_repeat import validate, RECHECK
from cost_calibrate import fit
from cost_report import CASES, METHODS, OLD, NEW, ORDER, read, summarize, table

DATA = ROOT/"evidence"/"cost"


class SweepCost(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.samples = read(DATA/"samples.csv")
        cls.history = read(DATA/"history.csv")

    def test_results(self):
        rows = list(summarize(self.samples, self.history))
        self.assertEqual(table(rows), (DATA/"summary.csv").read_text())
        self.assertEqual(len(rows), len(CASES)*len(METHODS))
        first = {r["method"]: r for r in rows[:len(METHODS)]}
        self.assertEqual(first[OLD]["chosen"], "line-xyx")
        self.assertEqual(first[NEW]["chosen"], "line-yxy")
        self.assertLess(first[NEW]["predicted_iter_ratio"], 1)
        self.assertGreater(first[NEW]["predicted_cost_ratio"], 1)
        self.assertEqual({r["chosen"] for r in rows if r["method"] == NEW}, {"line-xyx", "line-yxy"})
        for r in rows:
            if r["method"] in (OLD, NEW):
                self.assertTrue(0 < r["decision_us"] <= r["selection_us"] <= r["selection_p90_us"])
                self.assertTrue(0 < r["selection_pct"] < 100)

    def test_pairs(self):
        rows = list(pairs(DATA))
        self.assertEqual(table(rows), (DATA/"pairs.csv").read_text())
        for r in rows:
            self.assertTrue(r["low_ms"] <= r["paired_ms"] <= r["high_ms"])
            self.assertEqual(r["wins"] >= 15, r["high_ms"] < 0)

    def test_repeat(self):
        repeat = read(DATA/"repeat.csv")
        self.assertEqual(len(RECHECK), 9)
        self.assertEqual(len(validate(self.samples, self.history, repeat)), len(RECHECK)*len(METHODS))
        for field, value in (("selection_ns", "500"), ("predicted_iter_ratio", "2"), ("cpu", "-1")):
            with self.assertRaises(ValueError):
                validate(self.samples, self.history, [{**repeat[0], field: value}]+repeat[1:])

    def test_fit(self):
        pilot = read(DATA/"pilot.csv")
        cx, cy, slope, intercept, single = fit(pilot)
        self.assertEqual((round(cx), round(cy)), (289, 273))
        self.assertEqual([round(v, 3) for v in (slope, intercept, single)], [.037, .069, .068])
        with self.assertRaises(ValueError):
            fit(pilot[1:])
        with self.assertRaises(ValueError):
            fit([{**pilot[0], "global": "nan"}]+pilot[1:])

    def test_order(self):
        for column in zip(*ORDER):
            self.assertEqual(Counter(column), {i: 2 for i in range(5)})
        neighbours = Counter((a, b) for row in ORDER for a, b in zip(row, row[1:]))
        self.assertEqual(neighbours, {(a, b): 2 for a in range(5) for b in range(5) if a != b})

    def test_heat(self):
        rows = read(DATA/"balance.csv")
        self.assertEqual(len(rows), 65)
        names = set(METHODS) | {"jacobi", "line-x", "line-y", "line-add", "block-xy", "block-auto", "block-var", "adaptive-v1"}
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
            for key, value in (("chosen", "none"), ("predicted_cost_ratio", "nan"),
                               ("predicted_iter_ratio", "1.2"), ("sweep_x", "5"), ("strong_y", "5"),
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
        for rows in (self.samples[5:], self.samples[::-1],
                     [{**self.samples[0], "selection_ns": "1"}]+self.samples[1:]):
            with self.assertRaises(ValueError):
                list(summarize(rows, self.history))


if __name__ == "__main__":
    unittest.main()
