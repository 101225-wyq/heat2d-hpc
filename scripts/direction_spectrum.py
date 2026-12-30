"""Independent dense spectra for the 625-node diagnostic. Never part of solver timings."""
import argparse
from pathlib import Path

import numpy as np

from direction_report import CASES, METHODS, table


def factors(n, r):
    x = np.r_[0., np.linspace(1/(r*n), 1., n)]
    h = np.diff(x)
    weights = np.diag((np.r_[0., h]+np.r_[h, 0.])/2)
    incidence = np.diff(np.eye(n+1), axis=0)
    return weights, (incidence.T/h) @ incidence


def measure(nx, ny, rx, ry):
    wx, kx = factors(nx, rx)
    wy, ky = factors(ny, ry)
    dt = 1/(64*32)
    dx = dt*np.kron(wy, kx)
    dy = dt*np.kron(ky, wx)
    a = np.kron(wy, wx)+dx+dy
    diagonal = np.diag(np.diag(a))
    for name in METHODS:
        if name == "none":
            sym = a
        else:
            p = diagonal.copy()
            if name in ("line-x", "line-y"):
                direction = dx if name == "line-x" else dy
                p += direction-np.diag(np.diag(direction))
            lower = np.linalg.cholesky(p)
            sym = np.linalg.solve(lower, np.linalg.solve(lower, a).T)
        if not np.allclose(sym, sym.T, atol=2e-12, rtol=1e-12):
            raise ValueError("loss of symmetry")
        lam = np.linalg.eigvalsh(sym)
        if not (np.all(np.isfinite(lam)) and 0 < lam[0] <= lam[-1]):
            raise ValueError("expected a positive definite operator")
        yield dict(nx=nx, ny=ny, rx=rx, ry=ry, method=name, smallest=lam[0],
                   largest=lam[-1], condition=lam[-1]/lam[0])


def analyze(out):
    rows = [row for key in sorted(CASES) if key[0] == 24 for row in measure(*key)]
    lookup = {(r["rx"], r["ry"], r["method"]): r["condition"] for r in rows}
    swap = {"line-x": "line-y", "line-y": "line-x"}
    for (x, y, m), k in lookup.items():
        if not np.isclose(k, lookup[y, x, swap.get(m, m)], atol=1e-10, rtol=1e-9):
            raise ValueError("conditioning must agree on axis exchange")
    out.write_text(table(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    analyze(parser.parse_args().out)
