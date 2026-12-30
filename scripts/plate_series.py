"""Check the final cooling-plate fields against a continuous Fourier series."""
import argparse
import csv
import math
from pathlib import Path

try:
    import numpy as np
except ImportError:
    raise SystemExit("The optional full-field reference requires NumPy. See docs/plate-series.md.")


# Fixed benchmark in SI. Coordinates for the series are centered on the plate.
A, B, DEPTH = 0.030, 0.010, 0.003
K, CAPACITY, POWER = 160.0, 2.4e6, 20.0
INITIAL, END = 25.0, 8.0
ALPHA = K / CAPACITY
VOLUME = 4*A*B*DEPTH
RATE = POWER / (VOLUME/3 * CAPACITY)
PI = math.pi
X_MM, Y_MM = np.arange(49)*1.25, np.arange(17)*1.25
FILMS = (250, 2500)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def vertical_modes(count, bi):
    """Find mu = n*pi + phase. Keeping the phase separate avoids pole crossings."""
    base = PI*np.arange(count)
    low, high = np.zeros(count), np.full(count, PI/2)
    for _ in range(64):
        phase = (low + high)/2
        below = (base + phase)*np.sin(phase) < bi*np.cos(phase)
        low = np.where(below, phase, low)
        high = np.where(below, high, phase)
    mu = base + phase
    sign = (-1.0)**np.arange(count)
    sine, cosine = sign*np.sin(phase), sign*np.cos(phase)
    require(np.max(np.abs(mu*sine - bi*cosine)) < 1e-13, "Robin root residual")
    return mu, sine/mu, cosine


def tail_bound(bi, m_count, n_count):
    """Uniform temperature truncation bound in K, excluding roundoff."""
    x_tail = RATE*A**2*(2 + bi/3) / (ALPHA*PI**3*(m_count - 1)**2)
    x_sum = 1/3 + 2/PI*(1 + math.log(m_count - 1))
    y_tail = 2*RATE*bi*B**2*x_sum / (3*ALPHA*PI**4*(n_count - 1)**3)
    return x_tail + y_tail


def reference(h, m_count, n_count):
    """Temperature at all nodes, tail bound, integrated storage and surface loss."""
    bi = h*B/K
    mu, sinc, cosine = vertical_modes(n_count, bi)
    y_weight = 2*sinc / (1 + sinc*cosine)
    y_rate = ALPHA*(mu/B)**2

    # Fourier coefficients of the central third, using exact zeros at m = 3, 6, ...
    m = np.arange(m_count)
    x_weight = np.full(m_count, 1/3)
    pattern = np.array([0, 1, 1, 0, -1, -1])
    x_weight[1:] = math.sqrt(3)*pattern[m[1:] % 6] / (PI*m[1:])

    # Stream batches of x modes instead of storing a matrix of all mode pairs.
    x = X_MM*0.001/A - 1
    y = Y_MM*0.001/B - 1
    projected = np.zeros((x.size, n_count))
    for first in range(0, m_count, 256):
        ids = m[first:first+256]
        decay = ALPHA*(ids[:, None]*PI/A)**2 + y_rate
        response = -np.expm1(-decay*END) / decay
        projected += (np.cos(np.outer(x, PI*ids)) * x_weight[ids]) @ response
    field = INITIAL + RATE*((np.cos(np.outer(y, mu)) * y_weight) @ projected.T)

    # All m > 0 modes integrate to zero along x. Integrate edge flux in time
    # independently of storage so their sum can be tested against POWER*END.
    response = -np.expm1(-y_rate*END) / y_rate
    stored = CAPACITY*VOLUME*RATE*x_weight[0]*math.fsum(y_weight*sinc*response)
    loss = 4*A*DEPTH*h*RATE*x_weight[0]*math.fsum(y_weight*cosine*(END-response)/y_rate)
    return field, tail_bound(bi, m_count, n_count), stored, loss


def table(path, header, count):
    with path.open(newline="", encoding="ascii") as file:
        reader = csv.reader(file)
        require(next(reader, []) == header.split(","), f"unexpected {path.name} header")
        data = np.array([list(map(float, row)) for row in reader])
    require(data.shape == (count, len(header.split(","))) and np.isfinite(data).all(),
            f"invalid {path.name} size or values")
    return data


def verify(h, observed, summary):
    weights = np.ones_like(observed)
    weights[[0, -1], :] *= 0.5
    weights[:, [0, -1]] *= 0.5
    mean = np.average(observed, weights=weights)
    stored = CAPACITY*VOLUME*(mean - INITIAL)
    film, peak, avg, source, reported, loss, residual = summary[:7]
    require(film == h and abs(peak - observed.max()) < 1e-10 and abs(avg - mean) < 1e-10,
            "inconsistent film coefficient or field summary")
    require(abs(stored - reported) < 1e-9 and abs(source - POWER*END) < 1e-9
            and abs(stored + loss - source) < 1e-8 and abs(residual) < 1e-8,
            "inconsistent numerical heat budget")

    coarse, bound, _, _ = reference(h, 6144, 768)
    exact, tail, ref_stored, ref_loss = reference(h, 12288, 1536)
    difference = np.abs(exact - coarse).max()
    ref_balance = ref_stored + ref_loss - POWER*END
    require(difference < min(tail + bound, 1e-8) and tail < 5e-8 and abs(ref_balance) < 1e-9,
            "series refinement or integrated heat budget")
    error = np.abs(observed - exact)
    print(f"h={h} nodes={error.size} series_change_K={difference:.3e} tail_bound_K={tail:.3e}")
    print(f"  center_ref_C={exact[8, 24]:.8f} center_error_K={error[8, 24]:.3e} "
          f"max_error_K={error.max():.6e}")
    print(f"  stored_ref_J={ref_stored:.8f} loss_ref_J={ref_loss:.8f} "
          f"balance_ref_J={ref_balance:.3e}")
    print(f"  stored_difference_J={stored-ref_stored:+.6e} loss_difference_J={loss-ref_loss:+.6e}")
    require(error.max() + tail < 0.005 and error[8, 24] + tail < 0.003,
            "field error against the continuous solution")
    require(abs(stored - ref_stored) < 0.01 and abs(loss - ref_loss) < 0.01,
            "energy error against the continuous solution")


def run(case):
    rows = table(case / "field.csv", "h_W_m2K,x_mm,y_mm,temperature_C",
                 len(FILMS)*X_MM.size*Y_MM.size)
    summary = table(case / "summary.csv",
                    "h_W_m2K,peak_C,mean_C,source_J,stored_J,loss_J,residual_J,"
                    "max_error_K,grid_order,time_order", len(FILMS))
    xx, yy = np.meshgrid(X_MM, Y_MM)
    for h, block, line in zip(FILMS, np.split(rows, len(FILMS)), summary):
        require(np.all(block[:, 0] == h) and np.max(np.abs(block[:, 1] - xx.ravel())) < 1e-12
                and np.max(np.abs(block[:, 2] - yy.ravel())) < 1e-12, "grid or field order")
        verify(h, block[:, 3].reshape(xx.shape), line)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, type=Path, help="directory with field.csv and summary.csv")
    args = parser.parse_args()
    try:
        run(args.case)
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"plate series failed: {exc}\n")
