"""Replay variable-tile performance and numerical gates without scientific dependencies."""
from collections import Counter
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from pair_report import VAR_CASES, VAR_METHODS, VAR_ORDER, read, summarize, table

DATA = ROOT/"evidence"/"var"


class VariableRecords(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = [read(DATA/(name+".csv")) for name in ("samples", "history", "pairs", "segments")]

    def test_replay(self):
        rows = list(summarize(*self.inputs))
        self.assertEqual(table(rows), (DATA/"summary.csv").read_text())
        self.assertEqual(len(rows), len(VAR_CASES)*len(VAR_METHODS))
        for row in rows:
            self.assertEqual(row["rounds"], 20)
            self.assertGreater(row["speedup_auto"], 0)
            self.assertIn(row["wins_auto"], range(21))
            if row["method"] == "block-auto":
                self.assertEqual((row["speedup_auto"], row["wins_auto"]), (1., 0))

    def test_order(self):
        for column in zip(*VAR_ORDER):
            self.assertEqual(set(column), set(range(10)))
        neighbours = Counter((a, b) for row in VAR_ORDER for a, b in zip(row, row[1:]))
        self.assertEqual(neighbours, {(i, j): 1 for i in range(10) for j in range(10) if i != j})

    def test_groups(self):
        for record in self.inputs[3]:
            self.assertEqual(int(record["hits"]), min(2, int(record["short"])))
            if record["layout"] == "adjacent":
                n = int(record["nx"])
                starts = list(map(int, record["starts"].split()))
                pos = starts.index(n//2-1)
                self.assertEqual(starts[pos+1], n//2+2)
        self.assertTrue(any(r["layout"] == "adjacent" and r["hits"] == "1"
                            for r in self.inputs[2]))

    def test_balance(self):
        rows = read(DATA/"balance.csv")
        self.assertEqual(len(rows), len(VAR_METHODS)*5)
        self.assertEqual({(r["method"], r["case"]) for r in rows},
                         {(m, c) for m in VAR_METHODS
                          for c in ("insulated", "insulated_with_source", "NRRN", "DRNR", "DNDR")})
        for r in rows:
            self.assertEqual(int(r["steps"]), 200)
            for key in ("max_node", "max_region", "max_step"):
                self.assertTrue(0 <= float(r[key]) < 1e-12)
            self.assertTrue(0 <= float(r["max_cumulative"]) < 1e-11)

    def test_reject(self):
        for index, key, value in ((3, "starts", "0 4"), (3, "weight", "1"), (3, "hits", "-1"),
                                  (3, "optimum", "nan"), (2, "axis", "y"), (1, "iterations", "0"),
                                  (0, "rotation_delta", "1e-9"), (0, "spectral_delta", "1e-9"),
                                  (0, "global", "1e-12"), (0, "cumulative", "1e-11"),
                                  (0, "rtol", "1e-10"), (0, "error", "nan"), (0, "position", "5")):
            data = self.inputs.copy()
            if index == 0 and key != "position":
                data[index] = [{**r, key: value} if r["method"] == "block-var" else r for r in data[index]]
            else:
                data[index] = [{**data[index][0], key: value}]+data[index][1:]
            with self.subTest(index=index, key=key), self.assertRaises(ValueError):
                list(summarize(*data))
        with self.assertRaises(ValueError):
            list(summarize(self.inputs[0][10:], *self.inputs[1:]))


if __name__ == "__main__":
    unittest.main()
