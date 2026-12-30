"""Distinguish equal-limit solvers by their first PCG update on a tiny mesh."""
import csv
from itertools import combinations, product
from math import fsum, hypot, isfinite
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from implicit_reference import HEADER, REPORT, assemble, points, solve


def dot(x, y):
    return fsum(u*v for u, v in zip(x, y))


def groups(a, coords, limit):
    # Enumerate every cut mask on the tiny free axis. The common dt cancels.
    n = max(coords)+1
    weights = [fsum(-a[i][j] for i, x in enumerate(coords) if x == k
                    for j, y in enumerate(coords) if y == k+1) for k in range(n-1)]
    candidates = []
    for cuts in product((False, True), repeat=n-1):
        bounds = [0]+[i+1 for i, cut in enumerate(cuts) if cut]+[n]
        lengths = tuple(b-a for a, b in zip(bounds, bounds[1:]))
        if max(lengths) <= limit:
            gain = fsum(w for w, cut in zip(weights, cuts) if not cut)
            candidates.append((gain, lengths))
    # Pairing penalizes only interior singletons. Variable blocks count all.
    best = max(gain for gain, _ in candidates)
    ties = [sizes for gain, sizes in candidates if best-gain <= 32*sys.float_info.epsilon*best]

    def rank(sizes):
        singles = sizes.count(1) if limit == 3 else sizes[1:-1].count(1)
        return -singles, sizes

    lengths = max(ties, key=rank)
    labels = [i for i, size in enumerate(lengths) for _ in range(size)]
    return [labels[x] for x in coords]


def corrections(a, r, nodes):
    def blocks(keys):
        return [[value if i == j else 0.0 for value, j in zip(row, keys)]
                for row, i in zip(a, keys)]

    x = blocks([j for i, j in nodes])
    y = blocks([i for i, j in nodes])
    xy = blocks([(i//2, j//2) for i, j in nodes])
    xs, ys = zip(*nodes)
    adaptive = blocks(list(zip(groups(a, xs, 2), groups(a, ys, 2))))
    variable = blocks(list(zip(groups(a, xs, 3), groups(a, ys, 3))))

    def sweep(*matrices):
        z = [0.0]*len(r)
        for m in matrices:
            delta = solve(m, [v-dot(row, z) for v, row in zip(r, a)])
            z = [u+v for u, v in zip(z, delta)]
        return z

    zx, zy = solve(x, r), solve(y, r)
    return {"none": r, "jacobi": [v/row[i] for i, (row, v) in enumerate(zip(a, r))],
            "line-x": zx, "line-y": zy, "line-add": [(u+v)/2 for u, v in zip(zx, zy)],
            "line-xyx": sweep(x, y, x), "line-yxy": sweep(y, x, y), "block-xy": solve(xy, r),
            "block-auto": solve(adaptive, r), "block-var": solve(variable, r)}


def check(exe, path, rows, walls, same_tiles):
    dt = .0625
    matrix, mass, load, fixed = assemble(rows, walls, dt)
    free = [i for i in range(len(rows)) if i not in fixed]
    a = [[matrix[i][j] for j in free] for i in free]
    u = [rows[i][-1] for i in free]
    b = [mass[i]*rows[i][-1]+load[i]-fsum(matrix[i][j]*t for j, t in fixed.items())
         for i in free]
    r = [v-dot(row, u) for v, row in zip(b, a)]
    # Anchor the block partition at the first free node, even after elimination.
    left, bottom = rows[free[0]][:2]
    nodes = [(rows[i][0]-left, rows[i][1]-bottom) for i in free]
    with path.open("w", newline="") as f:
        csv.writer(f).writerows([HEADER, *rows])
    errors, predictions = [], {}
    for name, z in corrections(a, r, nodes).items():
        alpha = dot(r, z)/dot(z, [dot(row, z) for row in a])
        expected = [t+alpha*v for t, v in zip(u, z)]
        predictions[name] = expected
        # The loose tolerance lets the CLI expose exactly one PCG iteration.
        args = [exe, "implicit", str(path), "1", str(dt), *walls, ".99", "1", name]
        run = subprocess.run(args, capture_output=True, text=True, timeout=15)
        report = REPORT.fullmatch(run.stderr)
        if run.returncode or not report or report.group(3, 4) != ("1", "1"):
            raise ValueError(f"{args} expected one iteration, got {run.stderr}")
        out = [float(row["u"]) for row in csv.DictReader(run.stdout.splitlines())]
        if (len(out) != len(rows) or not all(map(isfinite, out))
                or any(out[i] != t for i, t in fixed.items())):
            raise ValueError(f"{args} invalid field")
        field = [out[i] for i in free]
        error = max(abs(t-v) for t, v in zip(field, expected))
        residual = hypot(*(v-dot(row, field) for v, row in zip(b, a)))/hypot(*b)
        if error > 2e-11 or not abs(residual-float(report[5])) < 1e-12:
            raise ValueError(f"{args} error {error}, residual {residual}, reported {report[5]}")
        errors.append(error)
    for p, q in combinations(predictions, 2):
        gap = max(abs(i-j) for i, j in zip(predictions[p], predictions[q]))
        if same_tiles and {p, q} == {"block-xy", "block-auto"}:
            if gap > 2e-11:
                raise ValueError("expected identical fixed and adaptive partitions")
        elif gap < 1e-6:
            raise ValueError(f"{p} and {q} first PCG updates are not distinct")
    return max(errors)


if __name__ == "__main__":
    grid = [(i, j, x, y, k, c, q, 20+u/8) for i, j, x, y, k, c, q, u in points()]
    transposed = sorted(((j, i, y, x, *m) for i, j, x, y, *m in grid), key=lambda p: (p[1], p[0]))
    with TemporaryDirectory() as tmp:
        file = Path(tmp)/"grid.csv"
        for sides, same in ((["N:-.5", "R:3:21", "N:.75", "R:1:19"], False),
                            (["D:20", "N:-.5", "D:20", "R:1:21"], False),
                            (["N:0", "D:20", "N:0", "D:20"], True)):
            peak = check(sys.argv[1], file, grid, sides, same)
            other = check(sys.argv[1], file, transposed, sides[2:]+sides[:2], same)
            print(f"{sides}, 10 methods on both axes, max first-step error {max(peak, other):.6g}")
