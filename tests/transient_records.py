"""Adversarial checks on the archived H125-H126 controls, traces and timings."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from direction_report import read
from transient_fit import ROOT, reconstruct
from transient_report import replay, timing_groups, validate
from transient_run import CASES, CONTROLS, KNOTS, MODES


class Evidence(unittest.TestCase):
    data = ROOT/"transient"

    @classmethod
    def setUpClass(cls):
        cls.controls, cls.checks, cls.history, cls.samples = [
            read(cls.data/f"{name}.csv") for name in ("controls", "audit", "history", "samples")]

    def test_replay(self):
        with redirect_stdout(StringIO()):
            replay(self.data)

    def test_split(self):
        train = {c for c in CONTROLS if c[1] in KNOTS and c[2] in MODES[:3]}
        self.assertEqual(len(train), 60)
        self.assertEqual(len(set(CASES)), 20)
        self.assertFalse(train.intersection(CASES))

    def test_bad_model(self):
        for change in (dict(share=0), dict(new_cost=1.), dict(old_iter=.5), dict(iy=1),
                       dict(split="new-mode"), dict(new="X")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                reconstruct([{**self.controls[0], **change}]+self.controls[1:])
        with self.assertRaises(ValueError):
            reconstruct(self.controls[:-1])

    def test_bad_audit(self):
        for change in (dict(error=.004), dict(residual=1.01e-13), dict(region=float("nan")),
                       dict(cumulative=1e-11), dict(spectral_delta=1e-9), dict(max_iter=0),
                       dict(steps=0), dict(node=1e-12), dict(transpose_delta=1.), dict(chosen="line-yxy")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                validate(self.controls, [{**self.checks[0], **change}]+self.checks[1:], self.history)

    def test_bad_trace(self):
        for change in (dict(first_crossing=1), dict(penultimate=1e-15), dict(residual=1e-11),
                       dict(step=0), dict(first="nan")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                validate(self.controls, self.checks, [{**self.history[0], **change}]+self.history[1:])

    def test_bad_order(self):
        for change in (dict(round=2), dict(cpu=-2), dict(total_ns=0), dict(selection_ns=2),
                       dict(position=1), dict(method="sweep-geometry")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                timing_groups([{**self.samples[0], **change}]+self.samples[1:])
        with self.assertRaises(ValueError):
            timing_groups(self.samples[:-1])


if __name__ == "__main__":
    unittest.main()
