"""Install to a temporary prefix, relocate it and check the installed programs."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_sine(directory):
    # Closed-form solutions of the PDE and the discrete scheme are different.
    # For dt = h^2/8 the sine mode is multiplied by cos^2(pi/(2*N)) per step.
    with (directory / "convergence.csv").open() as stream:
        levels = list(csv.DictReader(stream))
    require(len(levels) == 4, "expected four refinement levels")
    previous = None
    for n, row in zip((16, 32, 64, 128), levels):
        steps = n*n//8
        require((int(row["N"]), int(row["steps"]), float(row["dt"]), float(row["time"]))
                == (n, steps, 1/(8*n*n), 1/64), "unexpected grid or time")
        exact = math.exp(-math.pi**2 / 32)
        discrete = math.cos(math.pi/(2*n)) ** (2*steps)
        error = float(row["max_error"])
        require(abs(error - abs(discrete-exact)) <= 1e-12 and error > 0, "mode error")
        if previous is not None:
            order = math.log2(previous/error)
            require(1.9 <= order <= 2.1 and abs(float(row["order"])-order) <= 1e-12,
                    "unexpected refinement order")
        previous = error

    with (directory / "field.csv").open() as stream:
        field = list(csv.reader(stream))
    require(len(field) == (n+1)**2+1 and field[0] == ["i", "j", "u"], "field format")
    worst = 0.0
    for index, (i, j, u) in enumerate(field[1:]):
        y, x = divmod(index, n+1)
        require((int(i), int(j)) == (x, y), "node order")
        shape = math.sin(math.pi*x/n)*math.sin(math.pi*y/n)
        value = float(u)
        require(abs(value - discrete*shape) <= 1e-12, f"discrete field at ({x}, {y})")
        worst = max(worst, abs(value - exact*shape))
    require(abs(worst-error) <= 1e-12, "field disagrees with convergence.csv")
    print(f"Installed solver | {len(field)-1} nodes | max PDE error {worst:.12g} | order {order:.7f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--parallel", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        prefix = work / "initial"
        subprocess.run(["cmake", "--install", args.build.resolve(), "--prefix", prefix],
                       check=True, cwd=work)
        moved = prefix.rename(work / "moved prefix")
        binaries = moved / "bin"
        for name in ("LICENSE", "CITATION.cff", "two_layer.csv"):
            source = ROOT / ("examples" if name.endswith(".csv") else "") / name
            require((moved/"share"/"heat2d"/name).read_bytes() == source.read_bytes(), name)
        subprocess.run([binaries/"heat2d_solve", "verify", "results"], cwd=work, check=True)
        check_sine(work / "results")
        subprocess.run([sys.executable, "-B", ROOT/"scripts/examples.py", "--build", binaries,
                        *(["--parallel"] if args.parallel else [])], cwd=work, check=True)


if __name__ == "__main__":
    main()
