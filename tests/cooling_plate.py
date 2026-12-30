"""Cross-check the cooling plate CLI, reference and rejection paths."""
import argparse
import csv
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cooling_plate as case  # noqa: E402


class PlateChecks(unittest.TestCase):
    def test_control_volumes(self):
        for n in (4, 8, 16):
            areas = (case.WIDTH/(3*n))*(case.HEIGHT/n)
            # Integration weights are halved on each physical edge.
            weights = [(0.5 if i in (0, 3*n) else 1) * (0.5 if j in (0, n) else 1) * q
                       for i, j, x, y, k, c, q in case.nodes(n)]
            self.assertAlmostEqual(math.fsum(weights)*areas*case.DEPTH, 20.0, places=12)

    def test_insulated_limit(self):
        # With both films removed the total energy rise is exactly 20 W * 8 s.
        field, = case.solve(EXE, 0, 4, 128, 1)
        average, energy, _ = case.check_budget(field, 4, 8, 0)
        self.assertAlmostEqual(energy, 160, places=9)
        self.assertAlmostEqual(average, 25+160/8.64, places=10)
        self.assertGreater(max(field), average)
        self.assertAlmostEqual(field[6], field[32], places=10)

    def test_restart_and_reference(self):
        whole, = case.solve(EXE, 2500, 4, 128, 1)
        for t, (field, (expected, loss)) in enumerate(zip(
                case.solve(EXE, 2500, 4, 128, 8), case.reference(2500, 4, 128, 8)), 1):
            case.check_budget(field, 4, t, loss)
            case.field_error(field, expected)
        self.assertEqual(t, 8)
        self.assertEqual(whole, field)
        self.assertAlmostEqual(max(whole), 43.38637428, places=7)

    def test_series(self):
        self.assertAlmostEqual(case.series_peak(250, 768), 48.52739941, places=7)
        self.assertAlmostEqual(case.series_peak(2500, 768), 43.34341508, places=7)

    def test_corruption(self):
        rows = [case.HEADER] + [",".join(map(str, (*node, 25))) for node in case.nodes(4)]
        self.assertEqual(case.read_field("\n".join(rows), 4), [25.0]*65)
        for token in ("nan", "-inf", "inf"):
            bad = rows[:-1] + [rows[-1].rsplit(",", 1)[0]+","+token]
            with self.assertRaisesRegex(ValueError, "non-finite"):
                case.read_field("\n".join(bad), 4)
        rows[1] = rows[2]
        with self.assertRaisesRegex(ValueError, "coordinate"):
            case.read_field("\n".join(rows), 4)
        with self.assertRaisesRegex(ValueError, "count"):
            case.read_field("\n".join(rows[:-1]), 4)

    def test_independent_rejections(self):
        (ref, loss), = case.reference(250, 4, 128, 1)
        with self.assertRaisesRegex(ValueError, "energy"):
            case.check_budget(ref, 4, 8, -loss)
        perturbed = list(ref)
        perturbed[20] += 1
        perturbed[21] -= 1
        case.check_budget(perturbed, 4, 8, loss)
        with self.assertRaisesRegex(ValueError, "field error"):
            case.field_error(perturbed, ref)
        with self.assertRaisesRegex(ValueError, "order"):
            case.order([5, 3, 2], 2)
        with self.assertRaisesRegex(ValueError, "stability"):
            next(case.solve(EXE, 250, 4, 64, 1))

    def test_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/"plate"
            case.run(EXE.parent, out)
            for filename, header, count in (("summary", case.SUMMARY, 2),
                                             ("field", case.FIELD, 2*49*17),
                                             ("history", case.HISTORY, 18)):
                with (out/(filename+".csv")).open(encoding="ascii") as source:
                    rows = list(csv.reader(source))
                self.assertEqual(rows[0], header.split(","))
                self.assertEqual(len(rows), count+1)
                for row in rows[1:]:
                    self.assertEqual(len(row), len(rows[0]))
                    self.assertTrue(all(map(math.isfinite, map(float, row))))
            with self.assertRaisesRegex(ValueError, "empty"):
                case.run(EXE.parent, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path)
    args = parser.parse_args()
    EXE = args.build.resolve()/"heat2d_material"
    unittest.main(argv=[sys.argv[0]])
