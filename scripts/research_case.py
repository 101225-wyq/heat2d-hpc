"""Check temporal refinement and the full energy budget of a composite plate."""
import argparse
import csv
from decimal import Decimal, localcontext
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "examples/two_layer.csv"
LEVELS = (100, 200, 400, 800)
Y = (0, 0.35, 1)
K = (1, 1, 1, 4, 4, 4)
CAPACITY = (4, 4, 4, 1, 1, 1)
SOURCE = (32, 32, 32, 8, 8, 8)
COLUMNS = ("hot_C", "steps", "dt_s", "max_error_K", "stored_J",
           "source_J", "left_J", "right_J", "residual_J", "order")


def circuit(steps, hot):
    """A one-dimensional thermal network, independent of the 2D C++ code."""
    with localcontext() as ctx:
        ctx.prec = 40
        dt = Decimal("0.2") / steps
        temp = list(map(Decimal, (hot, 20, 20, 20, 20, 20)))
        left = right = Decimal(0)
        for _ in range(steps):
            # Resistances in series. Interface conductance = 1/(0.1/1 + 0.1/4).
            flux = [g * (a - b) for g, a, b in zip((5, 5, 8, 20, 20), temp, temp[1:])]
            # Subtract power generated in the two clamped half cells.
            left += dt * (flux[0] - Decimal("3.2"))
            right += dt * (-flux[-1] - Decimal("0.8"))
            for i in range(1, 5):
                power = flux[i-1] - flux[i] + Decimal("0.2") * SOURCE[i]
                temp[i] += dt * power / (Decimal("0.2") * CAPACITY[i])
        return tuple(map(float, temp)), float(left), float(right)


def read_field(text):
    rows = list(csv.reader(text.splitlines()))
    if len(rows) != 19 or rows[0] != "i,j,x,y,k,capacity,source,u".split(","):
        raise ValueError("expected a header and 18 nodes")
    field = []
    for index, row in enumerate(rows[1:]):
        j, i = divmod(index, 6)
        metadata = (i, j, i/5, Y[j], K[i], CAPACITY[i], SOURCE[i])
        if len(row) != 8 or tuple(map(float, row[:-1])) != metadata:
            raise ValueError(f"unexpected node or material at ({i}, {j})")
        t = float(row[-1])
        if not math.isfinite(t):
            raise ValueError(f"non-finite temperature at ({i}, {j})")
        field.append(t)
    return field


def check_field(field, reference, hot):
    profile, left, right = reference
    error = max(abs(t - profile[p % 6]) for p, t in enumerate(field))
    if not error <= 1e-12:
        raise ValueError(f"field error {error} K")
    # Unit thickness. The initial state already satisfies both fixed temperatures.
    storage, generation = [], []
    for j, dy in enumerate((0.175, 0.5, 0.325)):
        for i, dx in enumerate((0.1, 0.2, 0.2, 0.2, 0.2, 0.1)):
            change = field[6*j+i] - (hot if i == 0 else 20)
            storage.append(dx * dy * CAPACITY[i] * change)
            generation.append(dx * dy * SOURCE[i] * 0.2)
    stored, source = math.fsum(storage), math.fsum(generation)
    residual = math.fsum((stored, -source, -left, -right))
    if not abs(residual) <= 1e-12:
        raise ValueError(f"energy residual {residual} J")
    return error, stored, source, left, right, residual


def study(build, hot):
    previous = previous_delta = None
    results = []
    for steps in LEVELS:
        dt = 0.2 / steps
        cmd = [build / "heat2d_material", "solve", INPUT, str(steps), str(dt),
               f"D:{hot}", "D:20", "N:0", "N:0"]
        field = read_field(subprocess.check_output(cmd, text=True, timeout=30))
        metrics = check_field(field, circuit(steps, hot), hot)
        order = ""
        if previous is not None:
            delta = max(abs(a-b) for a, b in zip(previous, field))
            if delta <= 0:
                raise ValueError("time refinement did not change the solution")
            if previous_delta is not None:
                order = math.log2(previous_delta / delta)
                if not 0.95 <= order <= 1.05:
                    raise ValueError(f"unexpected temporal order {order}")
            previous_delta = delta
        results.append((hot, steps, dt, *metrics, order))
        previous = field
    return results


def write_table(out, results):
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(COLUMNS)
    writer.writerows(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path, help="CMake binary directory")
    parser.add_argument("--hot", type=int, default=100, help="left temperature in °C (40 to 200)")
    parser.add_argument("--csv", type=Path, help="also save a new CSV file, never overwrite")
    args = parser.parse_args()
    if not 40 <= args.hot <= 200:
        parser.error("--hot must be an integer from 40 to 200")
    try:
        results = study(args.build.resolve(), args.hot)
        if args.csv:
            with args.csv.open("x", newline="", encoding="utf-8") as out:
                write_table(out, results)
        write_table(sys.stdout, results)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        parser.exit(1, f"research case failed: {exc}\n")


if __name__ == "__main__":
    main()
