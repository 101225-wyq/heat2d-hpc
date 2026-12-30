"""Adversarial checks for the two-layer research example, no solver required."""
import csv
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import research_case as case  # noqa: E402


class ResearchChecks(unittest.TestCase):
    def setUp(self):
        self.rows = list(csv.reader(case.INPUT.read_text().splitlines()))
        self.ref = case.circuit(100, 100)
        for p, row in enumerate(self.rows[1:]):
            row[-1] = str(self.ref[0][p % 6])

    def field(self):
        return case.read_field("\n".join(",".join(row) for row in self.rows))

    def test_reference_and_budget(self):
        _, stored, source, left, right, residual = case.check_field(self.field(), self.ref, 100)
        self.assertAlmostEqual(stored, 49.65924674077, places=9)
        self.assertAlmostEqual(source, 4.0)
        self.assertAlmostEqual(left, 51.86106822428, places=9)
        self.assertAlmostEqual(right, -6.20182148351, places=9)
        self.assertLessEqual(abs(residual), 1e-12)

    def test_bad_values(self):
        for token in ("nan", "-inf", "inf"):
            self.rows[-1][-1] = token
            with self.assertRaisesRegex(ValueError, "non-finite"):
                self.field()

    def test_material_metadata(self):
        self.rows[4][4] = "2"
        with self.assertRaisesRegex(ValueError, "material"):
            self.field()

    def test_truncated_table(self):
        self.rows.pop()
        with self.assertRaisesRegex(ValueError, "18 nodes"):
            self.field()

    def test_energy_neutral_error(self):
        # Equal and opposite perturbations of equal-capacity control volumes.
        field = self.field()
        field[7] += 0.25
        field[8] -= 0.25
        with self.assertRaisesRegex(ValueError, "field error"):
            case.check_field(field, self.ref, 100)

    def test_omitted_left_wall_source(self):
        temps, left, right = self.ref
        with self.assertRaisesRegex(ValueError, "energy residual"):
            case.check_field(self.field(), (temps, left + 3.2 * 0.2, right), 100)


if __name__ == "__main__":
    unittest.main()
