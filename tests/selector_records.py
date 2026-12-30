"""Offline selector replay, order balance, heat budgets and negative controls."""
from collections import Counter
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from selector_report import CASES, FIXED, METHODS, ORDER, ROUNDS, read, summarize, table

DATA = ROOT/"evidence"/"selector"


class SelectorRecords(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.samples, cls.history = [read(DATA/(name+".csv")) for name in ("samples", "history")]

    def test_replay(self):
        results = list(summarize(self.samples, self.history))
        self.assertEqual(table(results), (DATA/"summary.csv").read_text())
        self.assertEqual(len(results), len(CASES)*len(METHODS))
        picks = [r for r in results if r["method"] == "adaptive" and r["split"] == "holdout"]
        self.assertEqual({r["chosen"] for r in picks}, set(FIXED))
        for row in picks:
            self.assertEqual(row["rounds"], ROUNDS)
            self.assertTrue(0 < row["decision_us"] <= row["selection_us"] <= row["selection_p90_us"])
            self.assertTrue(0 < row["selection_pct"] < 100)

    def test_order(self):
        self.assertEqual(ROUNDS % len(ORDER), 0)
        for col in zip(*ORDER):
            self.assertEqual(set(col), set(range(6)))
        pairs = Counter((a, b) for row in ORDER for a, b in zip(row, row[1:]))
        self.assertEqual(pairs, {(a, b): 1 for a in range(6) for b in range(6) if a != b})

    def test_heat(self):
        rows = read(DATA/"balance.csv")
        self.assertEqual(len(rows), 55)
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
        for key, value in (("chosen", "line-yxy"), ("strong_x", "5"), ("run_y", "5"),
                           ("selection_ns", "0"), ("decision_ns", "9999999999"), ("cpu", "-1"),
                           ("setup_ns", "1"), ("spectral_delta", "nan"), ("iterations", "0"),
                           ("node", "1e-12"), ("cumulative", "1e-11"), ("rtol", ".01")):
            rows = [{**r, key: value} if r["method"] == "adaptive" else r for r in self.samples]
            with self.subTest(key=key), self.assertRaises(ValueError):
                list(summarize(rows, self.history))
        for rows in (self.samples[6:], self.samples[::-1],
                     [{**self.samples[0], "decision_ns": "1"}]+self.samples[1:]):
            with self.assertRaises(ValueError):
                list(summarize(rows, self.history))
        i = next(i for i, r in enumerate(self.history) if r["method"] == "adaptive")
        history = self.history.copy()
        history[i] = {**history[i], "residual": "0"}
        with self.assertRaises(ValueError):
            list(summarize(self.samples, history))


if __name__ == "__main__":
    unittest.main()
