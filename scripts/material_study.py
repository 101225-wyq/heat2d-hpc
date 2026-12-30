"""Verify material CSV runs against two transient exact solutions and a composite wall."""
import argparse
import csv
from math import ceil, cos, exp, isfinite, log, pi, sin, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HEADER = "i,j,x,y,k,capacity,source,u".split(",")
INSULATED = ["N:0"]*4
WALLS = ["D:100", "D:20", "N:0", "N:0"]
END = 1/64


def call(exe, *args):
    result = subprocess.run([exe, *map(str, args)], capture_output=True, text=True,
                            stdin=subprocess.DEVNULL, timeout=90, check=False)
    if result.returncode:
        raise RuntimeError(result.stderr)
    return result.stdout


def solve(exe, path, xs, ys, properties, exact, walls):
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(HEADER)
        for j, y in enumerate(ys):
            for i, x in enumerate(xs):
                writer.writerow([i, j, x, y, *properties(x, y), exact(x, y, 0)])
    limit = float(call(exe, "limit", path, *walls))
    steps = ceil(END/(.8*limit))
    dt = END/steps
    result = call(exe, "solve", path, steps, dt, *walls)
    reader = csv.DictReader(result.splitlines())
    if reader.fieldnames != HEADER:
        raise ValueError("invalid output header")
    values = []
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            r = next(reader)
            expected = (i, j, x, y, *properties(x, y))
            if tuple(float(r[k]) for k in HEADER[:-1]) != expected or not isfinite(float(r["u"])):
                raise ValueError("unexpected node or non-finite temperature")
            values.append(float(r["u"]))
    if next(reader, None) is not None:
        raise ValueError("extra output node")
    return limit, steps, dt, values


def stretch(n, bias):
    return [s*(1+bias*(s-1)) for s in (i/n for i in range(n+1))]


def widths(axis):
    return [(axis[min(i+1, len(axis)-1)]-axis[max(i-1, 0)])/2 for i in range(len(axis))]


def layered(x, y):
    k = 1 if x < .5 else 4
    return k, 4/k, 32/k


def resistance(x):
    return min(x, .5)+max(x-.5, 0)/4


def slab_exact(x, y, t):
    r = resistance(x)
    length = resistance(1)
    return 100-80*r/length+16*r*(length-r)+10*sin(pi*r/length)*exp(-pi*pi*t/(4*length**2))


def smooth(x, y):
    k, capacity = 1+x+2*y, 1+x*y
    a, b = pi*x, pi*y
    q = (3*capacity+2*pi*pi*k*cos(a)*cos(b)
         + pi*(sin(a)*cos(b)+2*cos(a)*sin(b)))
    return k, capacity, q


def smooth_exact(x, y, t):
    return 20+3*t+cos(pi*x)*cos(pi*y)


def convergence(exe, path, profiles):
    for name, levels, props, exact, bc in (
        ("layers", (9, 27, 81, 243), layered, slab_exact, WALLS),
        ("smooth", (8, 16, 32, 64), smooth, smooth_exact, INSULATED),
    ):
        previous = None
        for n in levels:
            # Odd interval counts put x=1/2 exactly between adjoining nodes.
            xs, ys = ((stretch(n, 0), stretch(6, -.35)) if name == "layers"
                      else (stretch(n, .45), stretch(n, -.35)))
            limit, steps, dt, values = solve(exe, path, xs, ys, props, exact, bc)
            wx, wy = widths(xs), widths(ys)
            worst = total = 0
            for j, y in enumerate(ys):
                for i, x in enumerate(xs):
                    target = exact(x, y, END)
                    u = values[j*len(xs)+i]
                    error = abs(u-target)
                    worst = max(worst, error)
                    total += wx[i]*wy[j]*error**2
                    if n == levels[-1] and j == (len(ys)-1)//2:
                        profiles.append(dict(case=name, x=x, y=y, numerical=u, exact=target, error=error))
            l2 = sqrt(total)
            pm = pl = ""
            if previous:
                old_n, old_max, old_l2 = previous
                pm, pl = log(old_max/worst)/log(n/old_n), log(old_l2/l2)/log(n/old_n)
                if n in levels[-2:] and not (1.85 < pm < 2.15 and 1.85 < pl < 2.15):
                    raise ValueError(f"{name} at {n}: unexpected orders {pm}, {pl}")
            previous = (n, worst, l2)
            yield dict(case=name, nx=n, ny=len(ys)-1, time=END, steps=steps, dt=dt, dt_limit=limit,
                       max_error=worst, l2_error=l2, order_max=pm, order_l2=pl)


def contact(exe, path):
    # Exact steady resistance network. The interface is deliberately off-centre.
    xs, ys = [0, .04, .11, .29, .43, .68, .92, 1], [0, .2, .55, 1]
    interface = .36
    for left, right in ((1, 4), (4, 1), (1, 1000), (1000, 1)):
        def materials(x, y):
            return (left, 2*left, 0) if x < interface else (right, 3*right, 0)

        flux = 80/(interface/left+(1-interface)/right)

        def exact(x, y, t):
            # Evaluate from the nearer wall in thermal resistance coordinates.
            if x < interface:
                return 100-flux*x/left
            return 20+flux*(1-x)/right

        _, steps, _, values = solve(exe, path, xs, ys, materials, exact, WALLS)
        temp_error = flux_error = 0
        for j, y in enumerate(ys):
            row = values[j*len(xs):(j+1)*len(xs)]
            for i, x in enumerate(xs):
                temp_error = max(temp_error, abs(row[i]-exact(x, y, END)))
                if i:
                    # Integrate resistance piecewise, independently of the kernel.
                    dx1 = min(x, interface)-min(xs[i-1], interface)
                    dx2 = max(x, interface)-max(xs[i-1], interface)
                    measured = (row[i-1]-row[i])/(dx1/left+dx2/right)
                    flux_error = max(flux_error, abs(measured-flux))
        if not (temp_error < 1e-10 and flux_error/flux < 1e-10):
            raise ValueError("steady interface flux mismatch")
        yield dict(k_left=left, k_right=right, interface=interface, steps=steps,
                   exact_flux=flux, max_temperature_error=temp_error,
                   max_flux_error=flux_error, relative_flux_error=flux_error/flux)


def study(exe, output):
    profiles = []
    with TemporaryDirectory() as root:
        path = Path(root)/"grid.csv"
        results = list(convergence(exe, path, profiles))
        fluxes = list(contact(exe, path))
    for name, rows in (("convergence", results), ("contact", fluxes), ("profiles", profiles)):
        if output:
            output.mkdir(parents=True, exist_ok=True)
            with (output/(name+".csv")).open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    for row in results:
        print(row["case"], row["nx"], row["max_error"], row["order_max"], row["order_l2"])
    print("worst relative heat flux error", max(r["relative_flux_error"] for r in fluxes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    study(args.exe.resolve(), args.out)
