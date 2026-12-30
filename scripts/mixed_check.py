"""Independent control-volume and spectral checks for all 81 mixed wall layouts."""
import argparse
import csv
from itertools import product
from pathlib import Path
import subprocess

import numpy as np
from robin_spectrum import assemble


def reference(n, walls):
    # Assemble *full* control volumes before eliminating constrained nodes.
    # In CLI units k = alpha = 1, so the inward Neumann load is the gradient.
    h = [p[1] if p[0] == "R" else 0 for p in walls]
    mass, K = assemble(n, n, 1/n, 1/n, 1., 1., h)
    source = np.zeros(mass.size)
    fixed = np.full(mass.size, np.nan)
    width = np.full(n+1, 1/n)
    width[[0, -1]] *= .5
    nodes = np.arange(mass.size).reshape(n+1, n+1)
    faces = (nodes[:, 0], nodes[:, -1], nodes[0], nodes[-1])
    for ids, p in zip(faces, walls, strict=True):
        if p[0] == "D":
            fixed[ids] = p[1]
        else:
            source[ids] += width*(p[1] if p[0] == "N" else p[1]*p[2])
    return mass, K, source, fixed


def spectrum(mass, K):
    # Only the free subsystem propagates perturbations. Keep conductances
    # to fixed nodes on the diagonal of its principal submatrix.
    eigen = np.linalg.eigvalsh(K/np.sqrt(np.outer(mass, mass)))
    rate = K/mass[:, None]
    limit = 1/rate.diagonal().max()
    spectral = 2/eigen[-1]
    update = np.eye(mass.size)-limit*rate
    if (eigen[0] < -1e-11 or limit > spectral*(1+1e-13) or
            update.min() < -1e-13 or update.sum(axis=1).max() > 1+1e-13):
        raise ValueError("invalid monotonicity or spectral bound")
    # Probe homogeneous perturbations only, never disable the CLI guard.
    probe = 1.05*limit
    pulse = np.eye(mass.size)[int(rate.diagonal().argmax())]
    low = np.min(pulse-probe*(rate @ pulse))
    np.testing.assert_allclose(low, -.05, rtol=1e-12)
    return limit, spectral, probe, np.max(abs(1-probe*eigen)), low


def reject(cmd):
    result = subprocess.run(cmd, capture_output=True)
    if result.returncode <= 0 or result.stdout or not result.stderr:
        raise ValueError(f"expected a clean rejection for {cmd}")


def compare(binary, n, walls, steps=17, initial=20):
    args = [":".join(map(str, p)) for p in walls]
    mass, K, source, fixed = reference(n, walls)
    free = np.isnan(fixed)
    spec = spectrum(mass[free], K[np.ix_(free, free)])
    dt = float(subprocess.check_output([binary, "limit", str(n), *args]))
    np.testing.assert_allclose(dt, spec[0], atol=0, rtol=1e-14)
    cmd = [binary, "uniform", str(n)]
    reject([*cmd, "1", str(float(np.nextafter(dt, np.inf))), str(initial), *args])

    u = np.where(free, float(initial), fixed)
    energy0 = mass @ u
    # Column sums cancel all internal conductances, leaving Robin sinks.
    sink = K.sum(axis=0)
    incoming = error = residual = 0.
    for step in range(steps+1):
        if step in (0, 1, steps):
            rows = subprocess.check_output(
                [*cmd, str(step), str(dt), str(initial), *args], text=True).splitlines()
            if not rows or rows[0] != "i,j,u":
                raise ValueError("invalid output header")
            field = np.loadtxt(rows[1:], delimiter=",")
            j, i = np.indices((n+1, n+1))
            np.testing.assert_array_equal(field[:, :2], np.c_[i.ravel(), j.ravel()])
            actual = field[:, 2]
            if field.shape[1] != 3 or not np.isfinite(actual).all():
                raise ValueError("invalid temperature field")
            np.testing.assert_array_equal(actual[~free], fixed[~free])
            error = max(error, np.max(np.abs(actual-u)))
            residual = max(residual, abs(mass @ actual-energy0-incoming))
        if step == steps:
            break
        net = source-K @ u
        # At a fixed corner the reservoir cancels both conduction and the
        # adjacent natural face's half segment. No final-temperature input.
        reaction = -net[~free].sum()
        incoming += dt*(source.sum()-sink @ u+reaction)
        u[free] += dt*net[free]/mass[free]
    if not (error < 1e-11 and residual < 1e-11):
        raise ValueError(f"{args}: field or heat mismatch {error}, {residual}")
    return [*args, n, steps, initial, dt, error, residual], [n, free.sum(), *spec]


def check(build, output):
    binary = build/"heat2d_mixed"
    n = 5
    candidates = {"D": [("D", 31)]*4,
                  "N": [("N", g) for g in (2, -4, 6, -1)],
                  "R": [("R", 1.75, 80), ("R", 6, 5), ("R", 3, 15), ("R", 2.5, 50)]}
    fields, spectra = [], []
    for case in map("".join, product("DNR", repeat=4)):
        walls = [candidates[kind][i] for i, kind in enumerate(case)]
        field, spec = compare(binary, n, walls)
        fields.append([case, *field])
        spectra.append([case, *spec])
    if not any(set(row[0]) == set("DNR") and row[-2] < 1 for row in spectra):
        raise ValueError("missing spectrally stable mixed case with undershoot")

    for i, j in product((0, 1), (2, 3)):
        args = ["N:0"]*4
        args[i], args[j] = "D:1", "D:2"
        reject([binary, "limit", str(n), *args])
        reject([binary, "uniform", str(n), "0", "0.001", "20", *args])

    for bad in ("D:", "R:2", "R:1:2:3", "N:1:2", "D:nan", "N:inf", "R:-1:0", "X:1"):
        reject([binary, "limit", str(n), bad, "N:0", "N:0", "N:0"])

    output.mkdir(parents=True, exist_ok=True)
    for name, header, rows in (
            ("independent", "case left right bottom top N steps initial dt max_field_error energy_residual", fields),
            ("spectrum", "case N free dt_monotone dt_spectral dt_probe rho_probe min_probe", spectra)):
        with (output/f"{name}.csv").open("w", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    check(args.build, args.output)
    for name, command in (("convergence", [args.build/"heat2d_mixed", "verify"]),
                          ("balance", [args.build/"mixed_balance"])):
        (args.output/(name+".csv")).write_bytes(subprocess.check_output(command))
    # Negative control: retaining all natural half faces while omitting
    # their compensation from the fixed-wall reaction must fail the budget.
    with (args.output/"balance.csv").open() as file:
        rows = list(csv.DictReader(file))
    if len(rows) != 5:
        raise ValueError("incomplete heat budget")
    for row in rows:
        delta = float(row["final"])-float(row["initial"])
        residual = delta+sum(float(row["out_"+key]) for key in "DNR")
        omitted = residual+float(row["natural_at_fixed"])
        if abs(residual) >= 1e-11 or ("fixed" in row["case"] and abs(omitted) < 1e-3):
            raise ValueError(f"invalid heat budget check for {row['case']}")
    if args.plot:
        from mixed_plot import plot
        plot(args.build/"heat2d_mixed", args.output)
