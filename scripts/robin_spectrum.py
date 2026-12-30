"""Independent finite-volume check of explicit Robin time step limits."""
import argparse
import csv
from pathlib import Path

import numpy as np


def assemble(nx, ny, dx, dy, alpha, k, h):
    # Nodal volumes have half width at a wall, quarter area at a corner.
    wx, wy = np.full(nx+1, dx), np.full(ny+1, dy)
    wx[[0, -1]] *= 0.5
    wy[[0, -1]] *= 0.5
    mass = (k/alpha)*np.outer(wy, wx).ravel()
    K = np.zeros((mass.size, mass.size))

    def link(a, b, conductance):
        K[a, a] += conductance
        K[b, b] += conductance
        K[a, b] -= conductance
        K[b, a] -= conductance

    # Each internal face is shared. Wall conductances act on the diagonal
    # for perturbations about a trajectory with the same ambient temperatures.
    left, right, bottom, top = h
    for j, height in enumerate(wy):
        for i, width in enumerate(wx):
            p = j*(nx+1)+i
            if i < nx:
                link(p, p+1, k*height/dx)
            if j < ny:
                link(p, p+nx+1, k*width/dy)
            K[p, p] += height*(left*(i == 0)+right*(i == nx))
            K[p, p] += width*(bottom*(j == 0)+top*(j == ny))
    return mass, K


def analyze(name, h):
    nx, ny, dx, dy, alpha, k = 6, 4, 0.25, 0.125, 0.5, 2.0
    mass, K = assemble(nx, ny, dx, dy, alpha, k, h)
    rates = K/mass[:, None]
    eigen = np.linalg.eigvalsh(K/np.sqrt(np.outer(mass, mass)))
    np.testing.assert_allclose(K, K.T)
    assert eigen[0] >= -1e-12
    monotone = 1/(2*alpha*(dx**-2 + dy**-2 + max(h[:2])/(k*dx) + max(h[2:])/(k*dy)))
    spectral = 2/eigen[-1]
    np.testing.assert_allclose(monotone, min(mass/K.diagonal()), rtol=1e-13, atol=0)
    update = np.eye(mass.size)-monotone*rates
    assert update.min() >= -1e-13 and update.sum(axis=1).max() <= 1+1e-13
    assert monotone <= spectral*(1+1e-13)
    assert max(abs(1-1.01*spectral*eigen)) > 1

    # Zero ambient, one hot node. A negative temperature violates positivity,
    # even if the spectral radius of the explicit step stays below one.
    dt = 1.05*monotone
    rho = max(abs(1-dt*eigen))
    hot = int(np.argmax(rates.diagonal()))
    pulse = np.eye(mass.size)[hot]
    low = min(pulse-dt*(rates@pulse))
    assert low < 0
    return [name, nx, ny, dx, dy, alpha, k, *h, monotone, spectral, dt, rho, low]


def main(output):
    rows = [analyze("insulated", (0, 0, 0, 0)),
            analyze("asymmetric", (1, 6, 3, 2)),
            analyze("strong", (0, 100, 0, 50))]
    np.testing.assert_allclose(rows[0][11], rows[0][12], rtol=1e-13, atol=0)
    assert any(row[-2] < 1 and row[-1] < 0 for row in rows)
    output.mkdir(parents=True, exist_ok=True)
    with (output/"spectrum.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("case nx ny dx dy alpha k h_left h_right h_bottom h_top "
                         "dt_monotone dt_spectral dt_probe rho_probe min_probe").split())
        for row in rows:
            writer.writerow([v if isinstance(v, str) else f"{v:.12g}" for v in row])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
