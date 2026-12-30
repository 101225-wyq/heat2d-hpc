"""Verify geometry calibration, audit integrity and paired comparisons without NumPy."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from direction_report import read, table
from geometry_fit import controls, fit
from geometry_focus import check as focus_check
from geometry_repeat import compare_repeat, paired
from geometry_report import CASES, METHODS, OLD, NEW, RECHECK, interpolation, summarize
from selector_report import indices

DATA = ROOT/"evidence"/"geometry"


class Geometry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.samples, cls.history, cls.repeat, cls.focus = (
            read(DATA/(k+".csv")) for k in ("samples", "history", "repeat", "focus"))

    def test_calibration(self):
        probe = read(DATA/"probe.csv")
        rows = list(controls(probe))
        self.assertEqual(table(rows), (DATA/"controls.csv").read_text())
        self.assertEqual((len(rows), sum(r["fit"] for r in rows)), (198, 72))
        self.assertEqual(len(fit(rows)), 18)
        # Compare actual gap indices, so renaming a training example cannot hide a leak.
        keys = {(r["n"], r["rx"], r["ry"], r["sx"], r["sy"], r["length"]): r["fit"] for r in rows}
        for n, name, rx, ry, split, _ in CASES:
            x, y = (indices(n, name, a) for a in "xy")
            key = (n, rx, ry, x[0], y[0], len(x))
            if split == "prior":
                self.assertEqual(keys[key], 0)
            else:
                self.assertNotIn(key, keys)
        for bad in (probe[1:], probe[::-1], [{**probe[0], "region": "nan"}]+probe[1:]):
            with self.assertRaises(ValueError):
                list(controls(bad))

    def test_domain(self):
        self.assertAlmostEqual(interpolation(30, "run-8-8-3", 20, 12),
                               (.0800+0+.0457+.0623)/4)
        self.assertAlmostEqual(interpolation(30, "run-8-8-3", 12, 20),
                               -interpolation(30, "run-8-8-3", 20, 12))
        for n, name, x, y in ((24, "four-chain", 24, 16), (40, "four-chain", 24, 16),
                              (28, "triple", 16, 8), (32, "edge-chain", 16, 8),
                              (32, "x-extra", 16, 8), (28, "offset-chain", 16, 12),
                              (32, "four-chain", 40, 16), (32, "run-8-8-5", 24, 16)):
            self.assertIsNone(interpolation(n, name, x, y))

    def test_archive(self):
        rows = list(summarize(self.samples, self.history))
        self.assertEqual(table(rows), (DATA/"summary.csv").read_text())
        self.assertEqual(len(rows), len(CASES)*len(METHODS))
        before, after = ([r for r in rows if r["method"] == m] for m in (OLD, NEW))
        for a, b in zip(before, after):
            if b["split"] == "prior":
                self.assertEqual((a["chosen"], b["chosen"]), ("line-yxy", "line-xyx"))
                self.assertLess(b["iterations"], a["iterations"])
            if not b["geometry_used"]:
                self.assertEqual(a["predicted_iter_ratio"], b["predicted_iter_ratio"])
                self.assertEqual(a["chosen"], b["chosen"])
        self.assertEqual(table(paired(DATA)), (DATA/"pairs.csv").read_text())
        self.assertEqual(len(compare_repeat(self.samples, self.history, self.repeat)), 5*len(RECHECK))
        self.assertEqual(len(focus_check(self.samples, self.history, self.focus)), 10)

    def test_heat(self):
        rows = read(DATA/"balance.csv")
        self.assertEqual(len(rows), 70)
        names = set(METHODS) | {"jacobi", "line-x", "line-y", "line-add", "block-xy", "block-auto",
                                "block-var", "adaptive", "adaptive-v1"}
        self.assertEqual({(r["method"], r["case"]) for r in rows}, {(m, c) for m in names
                          for c in ("insulated", "insulated_with_source", "NRRN", "DRNR", "DNDR")})
        for r in rows:
            self.assertEqual(int(r["steps"]), 200)
            self.assertTrue(all(0 <= float(r[k]) < 1e-12 for k in ("max_node", "max_region", "max_step")))
            self.assertTrue(0 <= float(r["max_cumulative"]) < 1e-11)

    def test_corruption(self):
        for field, value in (("geometry_used", "0"), ("predicted_iter_ratio", "1"),
                             ("predicted_cost_ratio", "nan"), ("selection_ns", "0"),
                             ("chosen", "line-yxy"), ("residual", "1e-9"), ("global", "1e-7"),
                             ("spectral_delta", "inf"), ("error", ".005"), ("cumulative", "1e-9")):
            bad = [{**r, field: value} if r["method"] == NEW else r for r in self.samples]
            with self.subTest(field=field), self.assertRaises(ValueError):
                list(summarize(bad, self.history))
        for audit, batch in ((compare_repeat, self.repeat), (focus_check, self.focus)):
            for field, value in (("cpu", "-1"), ("setup_ns", "0"), ("position", "8"), ("iterations", "1")):
                with self.assertRaises(ValueError):
                    audit(self.samples, self.history, [{**batch[0], field: value}]+batch[1:])


if __name__ == "__main__":
    unittest.main()
