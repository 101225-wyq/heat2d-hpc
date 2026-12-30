"""Diagnose PCG on small grids using independent dense inverse actions."""
import argparse
from pathlib import Path

import numpy as np

from direction_report import CASES, DUAL_METHODS, table
from direction_spectrum import factors


def actions(a, nx):
    identity = np.eye(len(a))
    j, i = np.divmod(np.arange(len(a)), nx+1)
    x = np.linalg.inv(a * np.equal.outer(j, j))
    y = np.linalg.inv(a * np.equal.outer(i, i))

    def sweep(first, second):
        # Congruence form, independent of the production residual updates.
        e = identity-a @ first
        return first + first @ e + e.T @ second @ e

    tile = np.equal.outer(i//2, i//2) & np.equal.outer(j//2, j//2)
    return {"none": identity, "jacobi": np.diag(1/np.diag(a)), "line-x": x, "line-y": y,
            "line-add": (x+y)/2, "line-xyx": sweep(x, y), "line-yxy": sweep(y, x),
            "block-xy": np.linalg.inv(a*tile)}


def measure(nx, ny, rx, ry):
    wx, kx = factors(nx, rx)
    wy, ky = factors(ny, ry)
    a = np.kron(wy, wx)+(np.kron(wy, kx)+np.kron(ky, wx))/2048
    operators = actions(a, nx)
    for name in DUAL_METHODS:
        g = operators[name]
        if not np.allclose(g, g.T, atol=1e-10, rtol=1e-11):
            raise ValueError("nonsymmetric preconditioner")
        lower = np.linalg.cholesky((g+g.T)/2)
        eigen = np.linalg.eigvalsh(lower.T @ a @ lower)
        if not (np.isfinite(eigen).all() and eigen[0] > 0):
            raise ValueError("expected positive definite operator")
        yield dict(nx=nx, ny=ny, rx=rx, ry=ry, method=name, smallest=eigen[0],
                   largest=eigen[-1], condition=eigen[-1]/eigen[0])


def analyze(out):
    rows = [row for key in sorted(CASES) if key[0] == 24 for row in measure(*key)]
    lookup = {(r["rx"], r["ry"], r["method"]): r["condition"] for r in rows}
    swap = {"line-x": "line-y", "line-y": "line-x", "line-xyx": "line-yxy", "line-yxy": "line-xyx"}
    for (x, y, m), k in lookup.items():
        if not np.isclose(k, lookup[y, x, swap.get(m, m)], atol=1e-10, rtol=1e-9):
            raise ValueError("conditioning must agree on axis exchange")
    out.write_text(table(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    analyze(parser.parse_args().out)
