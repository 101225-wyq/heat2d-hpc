"""Rotate the grid and its temperature by 180 degrees. Audit every step, without timing."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from direction_report import DUAL_METHODS, table
from direction_rhs import solve


def study(exe, path):
    for n in (24, 48):
        ref = None
        for method in DUAL_METHODS:
            field, original = solve(exe, path, n, "original", method)
            mirror, flipped = solve(exe, path, n, "reflected", method)
            if ref is None:
                ref = field
            delta = np.max(np.abs(field-mirror[::-1, ::-1]))
            if not (delta < 1e-9 and np.max(np.abs(ref-field)) < 1e-9):
                raise ValueError("inconsistent reflected or reference field")
            for row in (original, flipped):
                yield dict(**row, reflection_delta=delta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        args.out.write_text(table(list(study(args.exe.resolve(), Path(temp)/"input.csv"))))
