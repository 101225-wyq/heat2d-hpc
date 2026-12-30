"""Rebuild the English gallery from solver output and archived experiments."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from gallery_cases import cases
from gallery_diagrams import architecture, decomposition
from gallery_performance import parallel, scaling, optimization


def generate(build, out):
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as work:
        cases(build.resolve(), out, Path(work))
    parallel(out)
    scaling(out)
    optimization(out)
    decomposition(out)
    architecture(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True,
                        help="CMake directory containing heat2d_solve and heat2d_material")
    parser.add_argument("--out", type=Path, required=True,
                        help="Destination directory. Existing figures will be replaced.")
    args = parser.parse_args()
    generate(args.build, args.out)
