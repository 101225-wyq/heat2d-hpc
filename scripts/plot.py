"""Check Heat2D's serial sine case and plot the two CSV files without a GUI."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_case(directory):
    data = np.genfromtxt(directory / "convergence.csv", delimiter=",", names=True, ndmin=1)
    n, errors, time = data["N"], data["max_error"], data["time"]
    if len(n) < 2 or not np.all(np.isfinite(n) & (n >= 2) & (n == np.floor(n))):
        raise ValueError("expected at least two positive integer interval counts")
    if not np.all(np.diff(n) > 0) or not np.all(np.isfinite(errors) & (errors > 0)):
        raise ValueError("expected increasing N and finite, positive max_error")
    if not (np.allclose(time, 1/64) and np.allclose(data["dt"] * data["steps"], time)):
        raise ValueError("all grids must finish at t = 1/64")

    field = np.genfromtxt(directory / "field.csv", delimiter=",", names=True, ndmin=1)
    size = int(n[-1]) + 1  # N intervals have N+1 nodes along each axis.
    if field.size != size * size:
        raise ValueError("field size differs from the finest grid")
    k = np.arange(field.size)
    if not (np.array_equal(field["i"], k % size) and np.array_equal(field["j"], k // size)):
        raise ValueError("expected row-major (i,j) coordinates starting at (0,0)")
    u = field["u"].reshape(size, size)

    # Compute the finest-grid error independently of the C++ stencil.
    mode = np.sin(np.pi * np.linspace(0, 1, size))
    exact = np.outer(mode, mode) * np.exp(-2 * np.pi**2 * time[-1])
    measured = np.max(np.abs(u - exact))
    if not np.isclose(measured, errors[-1], rtol=1e-5, atol=1e-13):
        raise ValueError(f"field error {measured} differs from max_error {errors[-1]}")
    return n, errors, u


def plot(directory):
    n, errors, u = load_case(directory)
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    fig.suptitle("Heat2D    /    Serial verification at t = 1/64", fontsize=15, weight="bold")

    left.loglog(n, errors, "o-", color="#006e75", lw=2, label="Measured")
    reference = 2 * errors[0] * (n[0] / n)**2
    left.loglog(n, reference, "--", color="#b55218", label=r"$C N^{-2}$ reference")
    left.set_xticks(n, [str(int(value)) for value in n])
    left.minorticks_off()
    left.set(xlabel="Intervals per axis (N)", ylabel="Maximum absolute error")
    left.grid(alpha=0.25)
    left.legend(frameon=False)

    # j increases downwards, and the two outermost nodes sit exactly on the edges.
    axis = np.linspace(0, 1, len(u))
    image = right.pcolormesh(axis, axis, u, shading="gouraud", cmap="inferno", vmin=0)
    right.set(aspect="equal", xlabel="x", ylabel="y", ylim=(1, 0))
    fig.colorbar(image, ax=right, label="Temperature u", shrink=0.92)

    output = directory / "verification.png"
    fig.savefig(output, dpi=180)
    plt.close(fig)
    print(f"{output}  N={int(n[-1])}  max_error={errors[-1]:.8g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing convergence.csv and field.csv")
    try:
        plot(parser.parse_args().directory)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
