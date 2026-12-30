"""Independent discrete temperatures for the fixed-grid transient experiments."""
import csv

import numpy as np

from accuracy_modes import spectrum
from selector_report import gaps

METHODS = ("line-xyx", "line-yxy", "sweep-geometry", "sweep-transient")
# x and y wave numbers, followed by the initial coefficient.
_BASE = ((1, 1, 1.),)
MODES = {"mix": _BASE + ((3, 2, .1), (2, 0, .05)), "smooth": _BASE,
         "x": ((2, 0, .25),), "y": ((0, 2, .25),),
         "tilt-x": _BASE + ((2, 0, .05),), "tilt-y": _BASE + ((0, 2, .05),)}


def reference(n, layout, rx, ry, steps, mode):
    """Return (current and previous discrete fields, terminal discretization error)."""
    if mode not in MODES or steps < 1 or n < 8 or min(rx, ry) < 1:
        raise ValueError("invalid transient reference case")
    x, y = (np.r_[0., np.cumsum(gaps(n, layout, ratio, axis))]
            for ratio, axis in ((rx, "x"), (ry, "y")))
    lx, sx, ux = spectrum(x)
    ly, sy, uy = spectrum(y)
    dt = 1/(64*steps)

    def modes(t):
        return sum(a*np.exp(-np.pi**2*(i*i+j*j)*t) *
                   np.outer(np.cos(j*np.pi*y), np.cos(i*np.pi*x))
                   for i, j, a in MODES[mode])

    # The discrete operator separates after scaling by control volume.
    # Keep even the projection onto its zero mode on nonuniform grids.
    coeff = uy @ modes(0.) @ ux.T
    decay = np.log1p(dt*(ly[:, None]+lx))

    def layer(k):
        return 1+.25*dt*k + sy @ (coeff*np.exp(-k*decay)) @ sx.T

    ref = np.stack([layer(steps), layer(steps-1)])
    exact = 1+.25/64+modes(1/64)
    return ref, float(np.abs(ref[0]-exact).max())


def verify(folder, n, layout, rx, ry, steps, mode):
    """Check both layers of every method in export order, in row-major storage."""
    ref, _ = reference(n, layout, rx, ry, steps, mode)
    errors = {}
    with (folder/"fields.csv").open(newline="") as f:
        rows = csv.reader(f, strict=True)
        if next(rows, None) != ["method", "current", "previous"]:
            raise ValueError("unexpected transient field header")
        for method in METHODS:
            field = np.empty(((n+1)**2, 2))
            for point in field:
                row = next(rows, None)
                if not row or len(row) != 3 or row[0] != method:
                    raise ValueError(f"missing or misplaced data for {method}")
                point[:] = row[1:]
            delta = float(np.abs(field.T.reshape(ref.shape)-ref).max())
            if not delta < 1e-9:
                raise ValueError(f"{layout} {mode} {steps} {method} spectral mismatch: {delta}")
            errors[method] = delta
        if next(rows, None) is not None:
            raise ValueError("extra transient field data")
    return errors
