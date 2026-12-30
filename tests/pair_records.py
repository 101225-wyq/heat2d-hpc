"""Validate archived pairings, balanced timing, convergence and heat evidence without NumPy."""
from collections import Counter
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from pair_report import CASES, METHODS, ORDER, read, summarize, table

DATA = ROOT/"evidence"/"pair"


class PairRecords(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.samples = read(DATA/"samples.csv")
        cls.hist = read(DATA/"history.csv")
        cls.pairs = read(DATA/"pairs.csv")

    def test_replay(self):
        summary = list(summarize(self.samples, self.hist, self.pairs))
        self.assertEqual(table(summary), (DATA/"summary.csv").read_text())
        self.assertEqual(len(summary), len(CASES)*len(METHODS))
        # Where the partition is identical, compare convergence, never timing.
        for n, layout in CASES:
            blocks = {r["method"]: r for r in summary if int(r["nx"]) == n and r["layout"] == layout}
            if layout in ("uniform", "first", "inner-even"):
                for k in ("iterations", "residual", "error"):
                    self.assertEqual(blocks["block-auto"][k], blocks["block-xy"][k])
            auto = blocks["block-auto"]
            self.assertGreater(auto["speedup_fixed"], 0)
            self.assertIn(auto["wins_fixed"], range(19))

    def test_schedule(self):
        for column in zip(*ORDER):
            self.assertEqual(Counter(column), {m: 2 for m in range(9)})
        pairs = Counter((a, b) for row in ORDER for a, b in zip(row, row[1:]))
        self.assertEqual(pairs, {(i, j): 2 for i in range(9) for j in range(9) if i != j})

    def test_mixed_balance(self):
        rows = read(DATA/"balance.csv")
        self.assertEqual(len(rows), len(METHODS)*5)
        self.assertEqual({(r["method"], r["case"]) for r in rows},
                         {(m, c) for m in METHODS for c in
                          ("insulated", "insulated_with_source", "NRRN", "DRNR", "DNDR")})
        for r in rows:
            self.assertEqual(int(r["steps"]), 200)
            for key in ("max_node", "max_region", "max_step"):
                self.assertTrue(0 <= float(r[key]) < 1e-12)
            self.assertTrue(0 <= float(r["max_cumulative"]) < 1e-11)

    def test_coverage(self):
        for p in self.pairs:
            required = int(p["short"])-(p["layout"] == "adjacent")
            self.assertEqual(int(p["hits"]), required)

    def test_corruption(self):
        for k, v in (("starts", "0 1 4"), ("optimum", "1"), ("hits", "-1"), ("axis", "y")):
            changed = [{**self.pairs[0], k: v}]+self.pairs[1:]
            with self.subTest(key=k), self.assertRaises(ValueError):
                list(summarize(self.samples, self.hist, changed))
        for k, v in (("global", "1e-12"), ("cumulative", "1e-11"), ("error", "nan"),
                     ("spectral_delta", "1e-9"), ("rotation_delta", "1e-9"),
                     ("iterations", "12"), ("layout", "typo"), ("rtol", "1e-10")):
            changed = [{**r, k: v} if r["method"] == "block-auto" else r for r in self.samples]
            with self.subTest(key=k), self.assertRaises(ValueError):
                list(summarize(changed, self.hist, self.pairs))
        with self.assertRaises(ValueError):
            list(summarize(self.samples, self.hist[1:], self.pairs))
        with self.assertRaises(ValueError):
            list(summarize(self.samples[9:]+self.samples[:9], self.hist, self.pairs))


if __name__ == "__main__":
    unittest.main()
