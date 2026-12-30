"""Isolate Backward Euler time error, then compare two material problems at a common time."""
import argparse
import csv
from math import ceil, exp, isfinite, log2, pi, sin
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from material_study import (END, HEADER, INSULATED, WALLS, call, layered, slab_exact,
                            smooth, smooth_exact, stretch)


def write_grid(path, xy, material, initial):
    with path.open("w", newline="") as f:
        table = csv.writer(f)
        table.writerow(HEADER)
        for j, y in enumerate(xy[1]):
            for i, x in enumerate(xy[0]):
                table.writerow([i, j, x, y, *material(x, y), initial(x, y, 0)])


def field(text, count):
    rows = csv.DictReader(text.splitlines())
    u = [float(row["u"]) for row in rows]
    if rows.fieldnames != HEADER or len(u) != count or not all(map(isfinite, u)):
        raise ValueError("invalid final field")
    return u


def run(exe, *args):
    return subprocess.run([exe, *map(str, args)], capture_output=True, text=True,
                          stdin=subprocess.DEVNULL, timeout=90, check=False)


def implicit(exe, path, walls, steps, dt, count):
    result = run(exe, "implicit", path, steps, dt, *walls)
    if result.returncode:
        raise RuntimeError(result.stderr)
    stats = dict(pair.split("=") for pair in result.stderr.split())
    residual = float(stats["max_relative_residual"])
    if not 0 <= residual <= 1e-12:
        raise ValueError("invalid true relative residual")
    return field(result.stdout, count), int(stats["iterations"]), residual


def temporal(exe, path):
    n, end = 32, 1/16
    axis = stretch(n, 0)
    walls = ["D:0"]*4

    def mode(x, y, t):
        return 0 if x in (0, 1) or y in (0, 1) else sin(pi*x)*sin(pi*y)

    write_grid(path, (axis, axis), lambda x, y: (1, 1, 0), mode)
    limit = float(call(exe, "limit", path, *walls))
    if limit != 1/(4*n*n):
        raise ValueError("unexpected explicit limit")
    # Keep the spatial operator identical in both solutions.
    shape = [mode(x, y, 0) for y in axis for x in axis]
    rate = 8*n*n*sin(pi/(2*n))**2
    exact = exp(-rate*end)
    previous = None
    for steps in (4, 8, 16, 32, 64, 128, 256):
        dt = end/steps
        u, iterations, residual = implicit(exe, path, walls, steps, dt, len(shape))
        predicted = (1+dt*rate)**(-steps)
        center = u[len(u)//2]
        algebraic = max(abs(t-s*predicted) for t, s in zip(u, shape))
        error = max(abs(t-s*exact) for t, s in zip(u, shape))
        order = log2(previous/error) if previous else ""
        if not (0 < center < 1 and algebraic < 1e-9 and error > 0):
            raise ValueError(f"modal error {algebraic}, amplitude {center}")
        if previous and (error >= previous or (steps >= 128 and not .96 < order < 1.04)):
            raise ValueError(f"unexpected temporal order {order}")
        previous = error
        yield dict(ratio=dt/limit, steps=steps, dt=dt, numerical=center, exact=exact,
                   time_error=error, order=order, modal_error=algebraic,
                   iterations=iterations, max_relative_residual=residual)


def compare(exe, path):
    for case, axes, prop, exact, walls in (
        ("layers", (stretch(27, 0), stretch(6, -.35)), layered, slab_exact, WALLS),
        ("smooth", (stretch(16, .45), stretch(16, -.35)), smooth, smooth_exact, INSULATED),
    ):
        write_grid(path, axes, prop, exact)
        target = [exact(x, y, END) for y in axes[1] for x in axes[0]]
        limit = float(call(exe, "limit", path, *walls))
        stable = ceil(END/(.8*limit))
        explicit = field(call(exe, "solve", path, stable, END/stable, *walls), len(target))
        for method, count in (("explicit", stable), ("implicit", 1), ("implicit", 4),
                              ("implicit", 16), ("implicit", stable)):
            dt = END/count
            if method == "explicit":
                u, iterations, residual = explicit, "", ""
            else:
                u, iterations, residual = implicit(exe, path, walls, count, dt, len(target))
            error = max(abs(a-b) for a, b in zip(u, target))
            delta = max(abs(a-b) for a, b in zip(u, explicit))
            if error > (.08 if case == "layers" else .02):
                raise ValueError(f"{case} at {count} steps: error {error}")
            yield dict(case=case, method=method, time=END, steps=count, dt=dt, ratio=dt/limit,
                       max_error=error, max_difference_from_explicit=delta,
                       iterations=iterations, max_relative_residual=residual)


def check_cli(exe, tmp):
    path = Path(__file__).resolve().parents[1]/"examples"/"two_layer.csv"
    dt = .04
    if dt <= float(call(exe, "limit", path, *WALLS)):
        raise ValueError("need a step beyond the explicit limit")
    for method, extra in (("solve", []), ("implicit", [1e-12, 1]), ("implicit", [0, 20]),
                          ("implicit", [1e-12]), ("implicit", [1e-12, 0])):
        result = run(exe, method, path, 17, dt, *WALLS, *extra)
        if result.returncode != 1 or result.stdout or not result.stderr:
            raise ValueError(f"unexpected failure handling {method} {extra}")
        if extra == [1e-12, 1] and "did not converge at step 1" not in result.stderr:
            raise ValueError(result.stderr)
    def advance(source, steps):
        return call(exe, "implicit", source, steps, dt, *WALLS)
    tmp.write_text(advance(path, 7))
    if advance(tmp, 10) != advance(path, 17) or advance(tmp, 0) != tmp.read_text():
        raise ValueError("implicit restart mismatch")


def study(exe, out):
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"input.csv"
        check_cli(exe, path)
        results = list(temporal(exe, path))
        comparison = list(compare(exe, path))
    if out:
        out.mkdir(parents=True, exist_ok=True)
        for name, rows in (("convergence", results), ("comparison", comparison)):
            with (out/(name+".csv")).open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    print("final temporal order", results[-1]["order"],
          "max discrete mode error", max(row["modal_error"] for row in results))
    for row in comparison:
        print(row["case"], row["method"], row["steps"], row["max_error"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    study(args.exe.resolve(), args.out)
