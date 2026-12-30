"""Cross-check the implicit material CLI against a tiny dense direct solve."""
import csv
from itertools import product
from math import cos, fsum, hypot, isfinite, pi
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HEADER = "i,j,x,y,k,capacity,source,u".split(",")
X, Y = (0, .125, .3125, .6875, 1), (0, .25, .8125, 1)
REPORT = re.compile(r"unknowns=(\d+) nnz=(\d+) iterations=(\d+) max_iterations=(\d+) "
                    r"max_relative_residual=(\S+)\n?")


def points(cancel=False):
    for j, y in enumerate(Y):
        for i, x in enumerate(X):
            k, c = ((.5, 1.5), (3, 2.5), (7, 4))[0 if i < 2 else 1 + (j >= 2)]
            u = 2 + i - 1.5*j
            q = -16*c*u if cancel else 7*i - 3*j - 8
            yield i, j, x, y, k, c, q, u


def width(axis, i):
    return (axis[min(i+1, len(axis)-1)] - axis[max(0, i-1)]) / 2


def assemble(rows, walls, dt):
    xs = [r[2] for r in rows if r[1] == 0]
    ys = [r[3] for r in rows if r[0] == 0]
    n = len(rows)
    a = [[0.0]*n for _ in rows]
    mass, load, fixed = [], [], {}
    for p, (i, j, x, y, k, c, q, _) in enumerate(rows):
        dx, dy = width(xs, i), width(ys, j)
        mass.append(c*dx*dy/dt)
        load.append(q*dx*dy)
        a[p][p] += mass[p]
        # Each shared face adds one 2x2 block from two resistances in series.
        if i+1 < len(xs):
            link(a, p, p+1, xs[i+1]-x, dy, k, rows[p+1][4])
        if j+1 < len(ys):
            link(a, p, p+len(xs), ys[j+1]-y, dx, k, rows[p+len(xs)][4])
        areas = (dy if i == 0 else 0, dy if x == xs[-1] else 0,
                 dx if j == 0 else 0, dx if y == ys[-1] else 0)
        for area, wall in zip(areas, walls):
            if not area:
                continue
            kind, value, *ambient = wall.split(":")
            if kind == "D":
                fixed[p] = float(value)
            elif kind == "N":
                load[p] += area*k*float(value)
            else:
                a[p][p] += area*float(value)
                load[p] += area*float(value)*float(ambient[0])
    # Keep prescribed temperatures as unknowns with identity rows.
    for p, temperature in fixed.items():
        a[p] = [0.0]*n
        a[p][p], mass[p], load[p] = 1, 0, temperature
    return a, mass, load, fixed


def link(a, p, r, distance, area, k, other):
    g = area / (distance/(2*k) + distance/(2*other))
    for i, j in ((p, r), (r, p)):
        a[i][i] += g
        a[i][j] -= g


def solve(a, b):
    n = len(b)
    m = [row + [rhs] for row, rhs in zip(a, b)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(m[j][i]))
        m[i], m[pivot] = m[pivot], m[i]
        for j in range(i+1, n):
            factor = m[j][i]/m[i][i]
            for k in range(i+1, n+1):
                m[j][k] -= factor*m[i][k]
    u = [0.0]*n
    for i in reversed(range(n)):
        u[i] = (m[i][-1] - fsum(m[i][k]*u[k] for k in range(i+1, n))) / m[i][i]
    return u


def check(exe, path, rows, walls, dt, steps, options, layers=None):
    tolerance = float(options[0]) if options else 1e-12
    a, mass, load, fixed = assemble(rows, walls, dt)
    free = [i for i in range(len(rows)) if i not in fixed]
    nnz = sum(a[i][j] != 0 for i in free for j in free)
    reference = previous = [r[-1] for r in rows]
    peak = residual = 0.0
    count = longest = 0
    for step in range(1, steps+1):
        args = [exe, "implicit", str(path), str(step), str(dt), *walls, *options]
        run = subprocess.run(args, capture_output=True, text=True, timeout=15)
        report = REPORT.fullmatch(run.stderr)
        if run.returncode or not report:
            raise ValueError(f"{args} failed: {run.stderr}")
        data = csv.reader(run.stdout.splitlines())
        if next(data) != HEADER:
            raise ValueError(f"{args} wrong header")
        out = [tuple(map(float, r)) for r in data]
        if [r[:-1] for r in out] != [r[:-1] for r in rows] or not all(isfinite(r[-1]) for r in out):
            raise ValueError(f"{args} changed mesh/materials or returned invalid temperatures")
        u = [r[-1] for r in out]
        reference = solve(a, [m*t+s for m, t, s in zip(mass, reference, load)])
        peak = max(peak, max(abs(t-v) for t, v in zip(reference, u)))
        if peak > 2e-10 or any(u[i] != t for i, t in fixed.items()):
            raise ValueError(f"{args} temperature error {peak}")
        # Reconstruct reduced RHS from the preceding CLI output, not the direct solve.
        b = [mass[i]*previous[i]+load[i]-fsum(a[i][j]*t for j, t in fixed.items()) for i in free]
        norm = hypot(*b)
        error = hypot(*(v-fsum(a[i][j]*u[j] for j in free) for i, v in zip(free, b)))
        residual = max(residual, error/norm if norm else error)
        unknowns, entries, total, maximum = map(int, report.groups()[:4])
        reported = float(report[5])
        longest = max(longest, total-count)
        if ((unknowns, entries) != (len(free), nnz) or maximum != longest or maximum > 2000
                or total < count or not 0 <= reported <= tolerance or abs(reported-residual) > 1e-13
                or (norm == 0 and (error or reported or total != count))
                or (step == 1 and norm and not total)):
            raise ValueError(f"{args} inconsistent report {run.stderr} measured {residual}")
        if layers is not None:
            layers.append(u)
        previous, count = u, total
    return peak, residual, count


def compare(exe, path, method):
    options = [] if method == "jacobi" else ["1e-12", "2000", method]
    results = []
    for cancel in (False, True):
        rows = list(points(cancel))
        with path.open("w", newline="") as f:
            csv.writer(f).writerows([HEADER, *rows])
        if cancel:  # Q cancels the entire initial storage term for dt = 1/16.
            results.append(check(exe, path, rows, ["N:0"]*4, .0625, 1, options))
            continue
        sides = [("D:3.25", f"N:{g}", f"R:{i+1}:{2*i-3}")
                 for i, g in enumerate((.25, -.5, -.75, 1))]
        for walls in product(*sides):
            for dt, steps in ((.0001, 1), (.0625, 3)):
                results.append(check(exe, path, rows, walls, dt, steps, options))
    errors, residuals, iterations = zip(*results)
    print(f"{method}: 81 boundary patterns + zero RHS: max error {max(errors):.6g}, "
          f"max reconstructed relative residual {max(residuals):.6g}")
    return iterations


def check_transpose(exe, path, method_x, method_y):
    # Exchange x and y on the entire heterogeneous problem, including the
    # Dirichlet wall and the two distinct Robin data. The row stride changes.
    rows = list(points())
    swapped = [(j, i, y, x, *data) for i, j, x, y, *data in rows]
    swapped.sort(key=lambda r: (r[1], r[0]))
    walls = ["D:3.25", "R:3:-2", "N:0.75", "R:1:7"]
    horizontal, vertical = [], []
    residual = 0.0
    for method, grid, sides, layers in (
        (method_x, rows, walls, horizontal),
        (method_y, swapped, walls[2:]+walls[:2], vertical),
    ):
        with path.open("w", newline="") as f:
            csv.writer(f).writerows([HEADER, *grid])
        _, measured, _ = check(exe, path, grid, sides, .0625, 2, ["1e-12", "2000", method], layers)
        residual = max(residual, measured)
    delta = max(abs(u[j*len(X)+i]-v[i*len(Y)+j]) for u, v in zip(horizontal, vertical)
                for i, j, *_ in rows)
    if delta > 2e-10:
        raise ValueError(f"{method_x} vs transposed {method_y} mismatch {delta}")
    print(f"{method_x} vs transposed {method_y}, both layers: max difference {delta:.6g}, "
          f"max reconstructed relative residual {residual:.6g}")


def check_cost_sweep(exe, path, label, xs, ys, *, tolerance="1e-13", layered=False):
    # Retain nonuniform capacities, sources and initial temperatures even
    # in the two-axis cases with constant conductivity.
    rows = [(i, j, x, y, 1+j if layered else 1, 2+i%3, 5*i-3*j-8, 2+(7*i+3*j)%13)
            for j, y in enumerate(ys) for i, x in enumerate(xs)]
    swapped = [(j, i, y, x, *data) for i, j, x, y, *data in rows]
    swapped.sort(key=lambda r: (r[1], r[0]))
    walls = ["D:3.25", "R:3:-2", "N:0.75", "R:1:7"]
    selected = {"sweep-cost": [], "sweep-geometry": [], "sweep-transient": []}
    peak = residual = 0.0
    for grid, sides in ((rows, walls), (swapped, walls[2:]+walls[:2])):
        with path.open("w", newline="") as f:
            csv.writer(f).writerows([HEADER, *grid])
        results = {}
        for method in ("line-xyx", "line-yxy", *selected):
            layers = []
            error, measured, count = check(exe, path, grid, sides, 1/1024, 2,
                                           [tolerance, "2000", method], layers)
            peak, residual = max(peak, error), max(residual, measured)
            results[method] = count, layers
        # The price of a sweep need not be invariant under transposition.
        # Require a unique exact match without prescribing the chosen axis.
        fixed = [results["line-xyx"], results["line-yxy"]]
        for policy, fields in selected.items():
            if fixed.count(results[policy]) != 1:
                raise ValueError(f"{policy} {label} did not match a unique fixed sweep")
            fields.append(results[policy][1])
    for policy, fields in selected.items():
        delta = max(abs(u[j*len(xs)+i]-v[i*len(ys)+j]) for u, v in zip(*fields)
                    for i, j, *_ in rows)
        if delta > 2e-10:
            raise ValueError(f"{policy} {label} transpose mismatch {delta}")
        print(f"{policy} {label} and transpose: max error {peak:.6g}, "
              f"max reconstructed relative residual {residual:.6g}, max difference {delta:.6g}")


def check_transient_cli(exe, path):
    # Tiny dense systems exercise only the fallback. On this near-tie
    # layout, aliasing the new option to the old one must be detectable.
    def axis(start, ratio):
        h = 1/(30*ratio)
        nodes = [0.]
        for i in range(1, 30):
            k = min(3, max(0, i-start))
            nodes.append(k*h+(1-3*h)*(i-k)/27)
        return nodes + [1.]

    rows = [(i, j, x, y, 1, 1, .25, 1+cos(pi*x)*cos(pi*y))
            for j, y in enumerate(axis(19, 9)) for i, x in enumerate(axis(8, 17))]
    with path.open("w", newline="") as f:
        csv.writer(f).writerows([HEADER, *rows])
    args = [exe, "implicit", str(path), "40", str(1/(64*40)), *(["N:0"]*4), "1e-13"]
    results = {}
    for method in ("line-xyx", "line-yxy", "sweep-geometry", "sweep-transient"):
        run = subprocess.run([*args, "2000", method], capture_output=True, text=True, timeout=15)
        if run.returncode or not run.stdout or not REPORT.fullmatch(run.stderr):
            raise ValueError(f"{method} transient CLI failed: {run.stderr}")
        results[method] = run.stdout, run.stderr
    if (results["line-xyx"] == results["line-yxy"]
            or results["sweep-geometry"] != results["line-xyx"]
            or results["sweep-transient"] != results["line-yxy"]):
        raise ValueError("near-tie CLI selection did not match the expected fixed sweeps")
    run = subprocess.run([*args, "1", "sweep-transient"], capture_output=True, text=True, timeout=15)
    if run.returncode != 1 or run.stdout or "did not converge at step 1" not in run.stderr:
        raise ValueError("iteration limit must fail without producing a partial temperature file")
    print("Transient CLI: geometry=XYX, transient=YXY, limit failure produced no partial field")


def test(exe, path):
    # A silently ignored CLI option also solves the system but would produce
    # identical iteration counts across the entire heterogeneous test suite.
    methods = ("jacobi", "none", "line-x", "line-y", "line-add", "line-xyx", "line-yxy",
               "block-xy", "block-auto", "block-var")
    counts = [compare(exe, path, method) for method in methods]
    if len(set(counts)) != len(counts):
        raise ValueError("preconditioner selection did not change iteration counts")
    # A selector may reproduce a fixed method's entire history.
    # Check fields and residuals independently of that guard.
    for selector in ("adaptive-v1", "adaptive", "sweep-cost", "sweep-geometry", "sweep-transient"):
        compare(exe, path, selector)
        check_transpose(exe, path, selector, selector)
    for method_x, method_y in (("line-x", "line-y"), ("line-xyx", "line-yxy"),
                               ("line-add", "line-add"), ("block-xy", "block-xy"),
                               ("block-auto", "block-auto"), ("block-var", "block-var")):
        check_transpose(exe, path, method_x, method_y)
    # With conductivity constant along each row the three short gaps
    # give 12x the median free/free cut weight even after removing x=0.
    check_cost_sweep(exe, path, "strong chain",
                     [i/64 for i in (0, 12, 24, 25, 26, 27, 39, 51, 64)], Y, tolerance="1e-12", layered=True)
    # Normalized cut strengths after left-wall elimination are 20/10
    # for the two offset triples and 18/12 for the four-cut chains.
    check_cost_sweep(exe, path, "offset triples",
                     [i/128 for i in (0, 5, 25, 26, 27, 28, 48, 68, 88, 108, 128)],
                     [j/64 for j in (0, 10, 20, 30, 40, 41, 42, 43, 53, 64)])
    check_cost_sweep(exe, path, "four-cut chains",
                     [i/128 for i in (0, 16, 34, 35, 36, 37, 38, 56, 74, 92, 110, 128)],
                     [j/64 for j in (0, 12, 24, 25, 26, 27, 28, 40, 52, 64)])
    check_transient_cli(exe, path)
    args = [exe, "implicit", str(path), "1", "0.0625", *(["N:0"]*4), "1e-12", "2000", "invalid"]
    run = subprocess.run(args, capture_output=True, text=True, timeout=15)
    if run.returncode != 1 or run.stdout or not run.stderr:
        raise ValueError(f"{args} did not reject unknown preconditioner")


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        test(sys.argv[1], Path(tmp)/"material.csv")
