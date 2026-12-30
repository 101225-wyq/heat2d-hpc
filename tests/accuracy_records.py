"""Replay every recorded timing and reject corrupt accuracy gates and ordering."""
import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from accuracy_report import summarize, table  # noqa: E402

FOLDER = ROOT/"evidence"/"accuracy"


class AccuracyRecords(unittest.TestCase):
    def setUp(self):
        with (FOLDER/"samples.csv").open(newline="") as f:
            self.rows = list(csv.DictReader(f))

    def test_summary(self):
        self.assertEqual(table(summarize(self.rows)), (FOLDER/"summary.csv").read_text())

    def test_incomplete_design(self):
        with self.assertRaises(ValueError):
            summarize(self.rows[:-1])
        self.rows[0], self.rows[1] = self.rows[1], self.rows[0]
        with self.assertRaises(ValueError):
            summarize(self.rows)

    def test_invalid_gate(self):
        # Corrupt all repeats together, not just one copy of an invariant.
        for key, value in (("steps", "1"), ("residual", "nan"), ("error", "1"),
                           ("region", "1e-12"), ("cumulative", "1e-11"), ("predicted", "0"),
                           ("pc_delta", "1e-9"), ("setup_ns", "0"), ("iterations", "0")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                summarize([{**r, key: value} if r["method"] == "line-x" else r for r in self.rows])

    def test_equal_budget_does_not_imply_matched_errors(self):
        for row in self.rows:
            if row["suite"] == "matched" and row["method"] == "explicit":
                row["error"] = row["predicted"] = str(float(row["error"])*.9)
        with self.assertRaisesRegex(ValueError, "errors not matched"):
            summarize(self.rows)


if __name__ == "__main__":
    unittest.main()
