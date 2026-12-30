"""Verify a transient, edge-cooled plate using only the material CLI and Python."""
import argparse
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile


# SI units. The heated band occupies the middle third of the plate.
WIDTH, HEIGHT, DEPTH = 0.060, 0.020, 0.003
K, CAPACITY = 160.0, 2.4e6
POWER, AMBIENT, END = 20.0, 25.0, 8
SOURCE = POWER / (WIDTH / 3 * HEIGHT * DEPTH)
FILMS = (250, 2500)
FINE, STEPS = 16, 2048  # intervals along y, total time steps
HEADER = "i,j,x,y,k,capacity,source,u"
SUMMARY = ("h_W_m2K,peak_C,mean_C,source_J,stored_J,loss_J,residual_J,"
           "max_error_K,grid_order,time_order")
HISTORY = "h_W_m2K,time_s,peak_C,mean_C"
FIELD = "h_W_m2K,x_mm,y_mm,temperature_C"


def nodes(n):
    """Generate solver input metadata, including clipped source volumes."""
    for j in range(n + 1):
        for i in range(3*n + 1):
            fraction = 0.5 if i in (n, 2*n) else float(n < i < 2*n)
            yield i, j, WIDTH*i/(3*n), HEIGHT*j/n, K, CAPACITY, SOURCE*fraction


def read_field(text, n):
    rows = list(csv.reader(io.StringIO(text)))
    if len(rows) != (3*n+1)*(n+1)+1 or rows[0] != HEADER.split(","):
        raise ValueError("invalid header or node count")
    field = []
    for row, node in zip(rows[1:], nodes(n)):
        if len(row) != 8 or tuple(map(float, row[:-1])) != node:
            raise ValueError("unexpected coordinate or material")
        value = float(row[-1])
        if not math.isfinite(value):
            raise ValueError("non-finite temperature")
        field.append(value)
    return field


def solve(exe, h, n, steps, frames):
    """Advance in fixed chunks, restarting from the full precision CSV."""
    dt = END / steps
    if steps % frames:
        raise ValueError("unequal frame lengths")
    walls = ["N:0", "N:0", f"R:{h}:{AMBIENT}", f"R:{h}:{AMBIENT}"]
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "plate.csv"
        with path.open("w", newline="", encoding="ascii") as out:
            out.write(HEADER + "\n")
            csv.writer(out, lineterminator="\n").writerows((*node, AMBIENT) for node in nodes(n))
        limit = float(subprocess.check_output([exe, "limit", path, *walls], text=True, timeout=30))
        d = HEIGHT / n
        expected = CAPACITY / (4*K/d**2 + 2*h/d)
        if not math.isclose(limit, expected, rel_tol=1e-12) or not dt <= 0.7*limit:
            raise ValueError(f"check time step and stability limit {dt}, {limit}")
        cmd = [exe, "solve", path, str(steps // frames), str(dt), *walls]
        for frame in range(frames):
            text = subprocess.check_output(cmd, text=True, timeout=30)
            field = read_field(text, n)
            if frame + 1 < frames:
                path.write_text(text, encoding="ascii")
            yield field


def mode_history(h, n, steps, frames, m):
    """Propagate a single insulated x cosine mode along y, in temperature rise."""
    dt, d = END / steps, HEIGHT / n
    r = K * dt / (CAPACITY * d*d)
    cool = 2 * h * dt / (CAPACITY * d)
    angle = m * math.pi / (3*n)
    diagonal = 1 - 2*r - 4*r*math.sin(angle/2)**2
    basis = [math.cos(angle*i) for i in range(3*n + 1)]
    # Cosine projection of the source, trapezoidal on the heater interval.
    coefficient = (math.fsum(basis[n+1:2*n]) + (basis[n]+basis[2*n])/2) / (3*n)
    if m not in (0, 3*n):
        coefficient *= 2
    added = coefficient * SOURCE * dt / CAPACITY
    a = [0.0] * (n+1)
    loss = 0.0
    history = []
    for _ in range(frames):
        for _ in range(steps // frames):
            if m == 0:  # x-mean rise at both cooled edges, old time level
                loss += h * WIDTH * DEPTH * dt * (a[0]+a[-1])
            b = [(diagonal-cool)*a[0] + 2*r*a[1] + added]
            b.extend(diagonal*a[j] + r*(a[j-1]+a[j+1]) + added for j in range(1, n))
            b.append((diagonal-cool)*a[n] + 2*r*a[n-1] + added)
            a = b
        history.append((a, loss))
    return basis, history


def reference(h, n, steps, frames):
    """Reconstruct all nodes from the even modes. Odd modes vanish by symmetry."""
    modes = [mode_history(h, n, steps, frames, m) for m in range(0, 3*n+1, 2)]
    for frame in range(frames):
        yield [AMBIENT + math.fsum(basis[i]*rows[frame][0][j] for basis, rows in modes)
               for j in range(n+1) for i in range(3*n+1)], modes[0][1][frame][1]


def check_budget(field, n, time, loss):
    def weight(i, count):
        return 0.5 if i in (0, count) else 1.0

    if len(field) != (3*n + 1)*(n + 1):
        raise ValueError("invalid node count")
    rise = math.fsum((t-AMBIENT)*weight(i, 3*n)*weight(j, n)
                     for t, (i, j, *_) in zip(field, nodes(n))) / (3*n*n)
    stored = CAPACITY * WIDTH * HEIGHT * DEPTH * rise
    residual = math.fsum((stored, loss, -POWER*time))
    if not abs(residual) <= 1e-8:
        raise ValueError(f"energy residual {residual} J")
    return AMBIENT+rise, stored, residual


def field_error(field, expected):
    if len(field) != len(expected) or not all(map(math.isfinite, field + expected)):
        raise ValueError("invalid field")
    error = max(abs(a-b) for a, b in zip(field, expected))
    if error > 1e-9:
        raise ValueError(f"field error {error} K")
    return error


def series_peak(h, count):
    """Continuous center temperature for symmetric Newton cooling, h > 0."""
    bi = h*HEIGHT / (2*K)
    pi = math.pi
    horizontal = [(2*math.sin(m*pi/3)/(m*pi) if m else 1/3, (2*pi*m/WIDTH)**2)
                  for m in range(count)]
    terms = []
    for p in range(count // 6):
        lo, hi = p*pi, (p+0.5)*pi
        for _ in range(56):
            z = (lo+hi)/2
            if z * math.tan(z) < bi:
                lo = z
            else:
                hi = z
        vertical = 4*math.sin(z) / (2*z + math.sin(2*z))
        ky2 = (2*z/HEIGHT)**2
        horizontal_sum = 0.0
        for amplitude, kx2 in horizontal:
            rate = (K/CAPACITY) * (kx2+ky2)
            horizontal_sum -= amplitude * math.expm1(-rate*END) / rate
        terms.append(vertical * horizontal_sum)
    return AMBIENT + (SOURCE/CAPACITY) * math.fsum(terms)


def order(peaks, target):
    a, b, c = peaks
    if not a > b > c:
        raise ValueError("expected decreasing peak temperatures on refinement")
    value = math.log2((a-b)/(b-c))
    if not abs(value-target) <= 0.05*target:
        raise ValueError(f"unexpected observed order {value}")
    return value


def refined_peak(exe, h, n, steps):
    field, = solve(exe, h, n, steps, 1)
    _, ((_, loss),) = mode_history(h, n, steps, 1, 0)
    check_budget(field, n, END, loss)
    return max(field)


def study(exe, h):
    history = [(h, 0, AMBIENT, AMBIENT)]
    worst = 0.0
    computed = solve(exe, h, FINE, STEPS, END)
    predicted = reference(h, FINE, STEPS, END)
    for time, (field, (expected, loss)) in enumerate(zip(computed, predicted), 1):
        worst = max(worst, field_error(field, expected))
        mean, stored, residual = check_budget(field, FINE, time, loss)
        peak = max(field)
        if not peak > mean > history[-1][3] or not peak > history[-1][2]:
            raise ValueError("unexpected heating history")
        history.append((h, time, peak, mean))
    if len(history) != END + 1:
        raise ValueError("incomplete frame sequence")
    if abs(peak-field[len(field)//2]) > 1e-9:
        raise ValueError("expected the peak at the plate center")
    center = series_peak(h, 768)
    if not abs(center-series_peak(h, 384)) < 1e-6 or not abs(center-peak) < 0.003:
        raise ValueError(f"check continuous series {center} and numerical peak {peak}")
    grid_order = order([refined_peak(exe, h, FINE//scale, STEPS//scale**2)
                        for scale in (4, 2)] + [peak], 2)
    time_order = order([peak] + [refined_peak(exe, h, FINE, STEPS*scale)
                                for scale in (2, 4)], 1)
    summary = (h, peak, mean, POWER*END, stored, loss, residual, worst, grid_order, time_order)
    result = [(h, round(1000*x, 10), round(1000*y, 10), t) for (_, _, x, y, *_), t in zip(nodes(FINE), field)]
    return summary, history, result


def run(build, output):
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError("choose an empty or new output directory")
    results = [study(build / "heat2d_material", h) for h in FILMS]
    low, high = results[0][0], results[1][0]
    if not (low[1] > high[1] and low[2] > high[2] and low[5] < high[5]):
        raise ValueError("unexpected cooling response")
    for name, header, rows in [
        ("field", FIELD, [row for _, _, field in results for row in field]),
        ("history", HISTORY, [row for _, history, _ in results for row in history]),
        ("summary", SUMMARY, [low, high]),
    ]:
        with (output / (name+".csv")).open("x", newline="", encoding="ascii") as out:
            out.write(header + "\n")
            csv.writer(out, lineterminator="\n").writerows(rows)
    print((output / "summary.csv").read_text(encoding="ascii"), end="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path, help="CMake binary directory")
    parser.add_argument("--output", required=True, type=Path, help="new or empty CSV directory")
    args = parser.parse_args()
    try:
        run(args.build.resolve(), args.output)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        parser.exit(1, f"cooling plate failed: {exc}\n")


if __name__ == "__main__":
    main()
