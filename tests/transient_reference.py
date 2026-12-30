"""Optional NumPy checks independent of C++ and its time-stepping algorithm."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from accuracy_modes import spectrum
from transient_reference import METHODS, reference, verify


CASE = (8, "run-2-4-3", 11, 7)


def operators(start, ratio):
    # Assemble a small fixed layout directly, without the layout decoder.
    short = 1/(8*ratio)
    h = np.full(8, (1-3*short)/5)
    h[start:start+3] = short
    mass = np.diag((np.r_[0., h]+np.r_[h, 0.])/2)
    stiffness = np.diag(np.r_[0., 1/h]+np.r_[1/h, 0.])-np.diag(1/h, 1)-np.diag(1/h, -1)
    return np.r_[0., np.cumsum(h)], mass, stiffness


class Transient(unittest.TestCase):
    def test_generalized_eigenpairs(self):
        for axis, mass, stiffness in (operators(2, 11), operators(4, 7)):
            rates, basis, inverse = spectrum(axis)
            np.testing.assert_allclose(stiffness @ basis, (mass @ basis)*rates, atol=1e-11)
            np.testing.assert_allclose(inverse @ basis, np.eye(len(axis)), atol=1e-13)

    def test_two_layers_against_dense_backward_euler(self):
        x, mx, kx = operators(2, 11)
        y, my, ky = operators(4, 7)
        mass = np.kron(my, mx)
        stiffness = np.kron(my, kx)+np.kron(ky, mx)
        u, v = np.meshgrid(np.pi*x, np.pi*y)
        base = 1+np.cos(u)*np.cos(v)
        cx, cy = np.cos(2*u), np.cos(2*v)
        initial = {"smooth": base, "mix": base+.1*np.cos(3*u)*cy+.05*cx,
                   "x": 1+.25*cx, "y": 1+.25*cy,
                   "tilt-x": base+.05*cx, "tilt-y": base+.05*cy}
        for mode, start in initial.items():
            for steps in (1, 7):
                dt = 1/(64*steps)
                field = start.ravel()
                for _ in range(steps):
                    old = field
                    field = np.linalg.solve(mass+dt*stiffness, mass @ (old+.25*dt))
                layers, _ = reference(*CASE, steps, mode)
                np.testing.assert_allclose(layers.reshape(2, -1), [field, old], rtol=0, atol=2e-12)

    def test_export(self):
        args = (*CASE, 7, "mix")
        layers, _ = reference(*args)
        rows = [["method", "current", "previous"]]
        rows.extend([m, float(a), float(b)] for m in METHODS for a, b in layers.reshape(2, -1).T)
        with tempfile.TemporaryDirectory() as path:
            def check(data):
                with (Path(path)/"fields.csv").open("w", newline="") as f:
                    csv.writer(f).writerows(data)
                return verify(Path(path), *args)
            self.assertEqual(check(rows), dict.fromkeys(METHODS, 0.))
            for bad in (rows[1:], rows[:-1], rows+[rows[-1]],
                        rows[:-1]+[[METHODS[0], *rows[-1][1:]]],
                        rows[:-1]+[[METHODS[-1], "nan", rows[-1][2]]],
                        rows[:-1]+[[METHODS[-1], rows[-1][1], rows[-1][2]+1e-6]]):
                with self.assertRaises(ValueError):
                    check(bad)
        with self.assertRaises(ValueError):
            reference(*CASE, 0, "mix")
        with self.assertRaises(ValueError):
            reference(*CASE, 7, "unknown")


if __name__ == "__main__":
    unittest.main()
