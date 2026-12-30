"""Composite-wall CLI verification across four equal MPI row partitions."""
import argparse
import csv
from math import ceil, cos, exp, isfinite, log, pi, sqrt
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from material_study import END, HEADER, WALLS, layered, resistance, slab_exact, stretch, widths

LAYOUTS = ("on-cut", "one-row-off", "cross-cut")
LEVELS = (15, 31, 63, 127)


def solve(commands, path, xs, ys, data, walls, policy):
    # Only one input. Require identical metadata, row order and temperature
    # strings for the same dt and iteration count, including physical walls.
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADER)
        writer.writerows(data)

    def run(command, mode, *args):
        extra = [policy] if policy and command == commands[-1] and mode == "solve" else []
        result = subprocess.run([*command, mode, path, *map(str, args), *walls, *extra],
                                stdin=subprocess.DEVNULL, capture_output=True, timeout=90)
        if result.returncode:
            raise RuntimeError(result.stderr.decode(errors="replace"))
        return result.stdout

    limit = float(run(commands[0], "limit"))
    if not isfinite(limit) or limit <= 0:
        raise ValueError("invalid time step limit")
    steps = ceil(END/(.8*limit))
    dt = END/steps
    serial = run(commands[0], "solve", steps, dt)
    for cmd in commands[1:]:
        if run(cmd, "solve", steps, dt) != serial:
            raise ValueError(f"parallel CSV differs from serial for {cmd}")
    rows = list(csv.reader(serial.decode().splitlines()))
    if rows[0] != HEADER or len(rows) != 1+len(xs)*len(ys):
        raise ValueError("invalid CSV output")
    field = []
    for ref, row in zip(data, rows[1:]):
        if tuple(map(float, row[:-1])) != ref[:-1] or not isfinite(float(row[-1])):
            raise ValueError("geometry, properties or temperature changed unexpectedly")
        field.append(float(row[-1]))
    return steps, dt, field


def case(commands, path, layout, n, transient, low, high, policy):
    vertical = layout == "cross-cut"
    # cut indexes the first node of the upper/right material. MPI scatters
    # physical rows, including both end walls, starting at global row zero.
    cut = (n+1)//2 + int(layout == "one-row-off")
    if transient:
        # Keep the physical interface at 1/2 even when the partition ends a
        # row before it. Use the same gap 1/n across the two half-resistances.
        h = .5/n
        axis = [(.5-h)*i/(cut-1) if i < cut else 1-(.5-h)*(n-i)/(n-cut)
                for i in range(n+1)]
    else:
        axis = stretch(n, .35)
    face = (axis[cut-1]+axis[cut])/2
    across = stretch(7, -.25)
    xs, ys = (axis, across) if vertical else (across, axis)
    if len(ys) % 4 or (not vertical and cut-len(ys)//2 != int(layout == "one-row-off")):
        raise ValueError("unexpected row partition")
    if transient:
        if abs(face-.5) > 1e-15 or (low, high) != (1, 4):
            raise ValueError("transient interface must match the composite exact solution")
        r, length = resistance(.5), resistance(1)
        flux = 80/length-16*(length-2*r)-10*pi/length*cos(pi*r/length)*exp(-pi*pi*END/(4*length**2))
        walls = WALLS
    else:
        # A linear temperature ramp tangential to the interface drives heat
        # across every MPI cut, including those parallel to the heat gradient.
        flux = 80/(face/low+(1-face)/high)
        walls = [f"N:{flux/low}", f"N:{-flux/high}", "N:-3", "N:3"]

    def node(a, b, t):
        if transient:
            return (*layered(a, b), slab_exact(a, b, t))
        if a < face:
            return low, 2*low, 0, 100-flux*a/low+3*b
        return high, 3*high, 0, 20+flux*(1-a)/high+3*b

    def value(x, y, t):
        return node(x, y, t) if vertical else node(y, x, t)

    data = [(i, j, x, y, *value(x, y, 0)) for j, y in enumerate(ys) for i, x in enumerate(xs)]
    steps, dt, field = solve(commands, path, xs, ys, data, walls if vertical else walls[2:]+walls[:2], policy)
    wx, wy = widths(xs), widths(ys)
    worst = total = 0.
    for i, j, x, y, *_ in data:
        delta = abs(field[j*len(xs)+i]-value(x, y, END)[-1])
        worst = max(worst, delta)
        total += wx[i]*wy[j]*delta*delta

    def temperature(i, j):
        return field[j*len(xs)+i if vertical else i*len(xs)+j]

    face_error = 0.
    jump = 0.
    for j in range(len(across)):
        # Integrate the piecewise resistance over each link independently.
        # Only the steady state has equal flux on three *different* faces.
        def current(i):
            a, b = axis[i-1], axis[i]
            resistance_ab = (min(face, b)-min(face, a))/low+(max(face, b)-max(face, a))/high
            return (temperature(i-1, j)-temperature(i, j))/resistance_ab
        q = current(cut)
        face_error = max(face_error, abs(q/flux-1))
        if not transient:
            jump = max(jump, abs(q-current(cut-1))/flux, abs(q-current(cut+1))/flux)
    cut_error = 0.
    if not transient:
        # Recompute normal flux at the three MPI cuts. A vertical interface
        # carries a nonzero y component on both sides of the conductivity jump.
        for j in range(len(ys)//4, len(ys), len(ys)//4):
            for i in range(len(xs)):
                p = j*len(xs)+i
                k0, k1 = data[p-len(xs)][4], data[p][4]
                series = (ys[j]-ys[j-1])*(.5/k0+.5/k1)
                actual = (field[p-len(xs)]-field[p])/series
                target = -3*k1 if vertical else flux
                cut_error = max(cut_error, abs(actual/target-1))
        if not max(worst, face_error, jump, cut_error) < 1e-10:
            raise ValueError(f"steady interface failure {layout}: {worst}, {face_error}, {jump}, {cut_error}")
    return dict(case="transient" if transient else "steady", layout=layout, cols=len(xs),
                rows=len(ys), normal="x" if vertical else "y", first_upper_or_right=cut,
                face=face, k_left_or_bottom=low, k_right_or_top=high,
                steps=steps, dt=dt, max_error=worst, l2_error=sqrt(total),
                exact_flux=flux, relative_flux_error=face_error,
                relative_neighbor_jump="" if transient else jump,
                relative_cut_flux_error="" if transient else cut_error,
                order_max="", order_l2="", order_flux="")


def study(commands, path, policy=None):
    for layout in LAYOUTS:
        for low, high in ((1, 1000), (1000, 1)):
            yield case(commands, path, layout, 15, False, low, high, policy)
        previous = None
        for n in LEVELS:
            r = case(commands, path, layout, n, True, 1, 4, policy)
            if previous:
                old_n, old = previous
                for err, order in (("max_error", "order_max"), ("l2_error", "order_l2"),
                                   ("relative_flux_error", "order_flux")):
                    r[order] = log(old[err]/r[err])/log(n/old_n)
                    if n in LEVELS[-2:] and not 1.85 < r[order] < 2.15:
                        raise ValueError(f"{layout} {n} {order}: {r[order]}")
            if n == LEVELS[-1] and not (r["relative_flux_error"] < 5e-5 and r["max_error"] < .001):
                raise ValueError(f"{layout} exceeded transient error budget")
            previous = n, r
            yield r


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--mpiexec", default="mpiexec")
    p.add_argument("--policy", choices=("base", "batch", "compact", "both", "wall", "reuse", "wall-reuse", "operator"))
    args = p.parse_args()
    build = args.build.resolve()
    os.environ.update(OMP_NUM_THREADS="4", OMP_DYNAMIC="false")
    commands = [[build/"heat2d_material"], [build/"heat2d_material_omp"],
                [args.mpiexec, "-n", "4", build/"heat2d_material_mpi"]]
    with TemporaryDirectory() as temp:
        rows = list(study(commands, Path(temp)/"wall.csv", args.policy))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as target:
        out = csv.DictWriter(target, fieldnames=[*rows[0], "omp_threads", "mpi_ranks", "csv_identical"],
                             lineterminator="\n")
        out.writeheader()
        out.writerows(dict(row, omp_threads=4, mpi_ranks=4, csv_identical=1) for row in rows)
    print(len(rows), "cases, both parallel CSVs identical to serial")
