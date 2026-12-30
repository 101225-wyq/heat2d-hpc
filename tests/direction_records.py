"""Check archived fields, energy gates, convergence histories and timing order."""
import sys
import unittest
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from direction_report import CASES, METHODS, read, summarize, table

DATA = ROOT/"evidence"/"direction"


class DirectionRecords(unittest.TestCase):
    def setUp(self):
        self.samples = read(DATA/"samples.csv")
        self.steps = read(DATA/"history.csv")

    def test_replay(self):
        self.assertEqual(table(summarize(self.samples, self.steps)), (DATA/"summary.csv").read_text())

    def test_bad_step(self):
        for k, v in (("step", "2"), ("iterations", "0"), ("residual", "nan"), ("residual", "2e-13")):
            with self.subTest(k=k, v=v), self.assertRaises(ValueError):
                summarize(self.samples, [{**self.steps[0], k: v}]+self.steps[1:])
        with self.assertRaises(ValueError):
            summarize(self.samples, self.steps[1:])

    def test_order(self):
        self.samples[0], self.samples[1] = self.samples[1], self.samples[0]
        with self.assertRaises(ValueError):
            summarize(self.samples, self.steps)

    def test_bad_samples(self):
        for k, v in (("ry", "2"), ("setup_ns", "0"), ("iterations", "1"), ("rtol", "1e-8"),
                     ("cumulative", "1e-11"), ("region", "1e-12"), ("spectral_delta", "1e-9"),
                     ("transpose_delta", "1e-9"), ("field_delta", "nan"), ("error", "1")):
            with self.subTest(k=k), self.assertRaises(ValueError):
                summarize([{**r, k: v} if r["method"] == "line-y" else r for r in self.samples], self.steps)

    def test_spectra(self):
        rows = read(DATA/"spectrum.csv")
        kappa = {}
        for r in rows:
            lo, hi, cond = (float(r[k]) for k in ("smallest", "largest", "condition"))
            self.assertTrue(0 < lo <= hi and isclose(hi/lo, cond))
            key = (int(r["nx"]), int(r["ny"]), int(r["rx"]), int(r["ry"]), r["method"])
            self.assertNotIn(key, kappa)
            kappa[key] = cond
        self.assertEqual(set(kappa), {(*case, m) for case in CASES if case[0]==24 for m in METHODS})
        swap = {"line-x": "line-y", "line-y": "line-x"}
        for (nx, ny, x, y, m), k in kappa.items():
            self.assertTrue(isclose(k, kappa[ny, nx, y, x, swap.get(m, m)], rel_tol=1e-9))


if __name__ == "__main__":
    unittest.main()
