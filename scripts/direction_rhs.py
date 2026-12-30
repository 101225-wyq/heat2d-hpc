"""Change only the initial temperature on a doubly clustered square. No timing."""
import argparse
import csv
from math import pi, cos, exp
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from accuracy_report import table

DT = 1/2048
STEPS = 32
TOL = 1e-13


def temperature(coords, time, variant):
    def value(x, y):
        return (1+.25*time+exp(-2*pi*pi*time)*cos(x)*cos(y)
                +.10*exp(-13*pi*pi*time)*cos(3*x)*cos(2*y)+.05*exp(-4*pi*pi*time)*cos(2*x))
    if variant == "reflected":
        coords = [1-c for c in coords]
    u = np.array([[value(pi*x, pi*y) for x in coords] for y in coords])
    if variant == "symmetric":
        return (u+u.T)/2
    return u.T if variant == "transpose" else u


def solve(exe, path, n, variant, method):
    first = 1./n/64
    coords = [0.]+[first+(1-first)*(i-1)/(n-1) for i in range(1, n)]+[1.]
    if variant == "reflected":
        coords = [1-c for c in reversed(coords)]
    u = temperature(coords, 0., variant)
    gaps = np.diff(np.array(coords, dtype=np.longdouble))
    widths = (np.r_[0., gaps]+np.r_[gaps, 0.])/2
    volume = np.outer(widths, widths)
    initial = (volume*u).sum()
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("i", "j", "x", "y", "k", "capacity", "source", "u"))
        for j, y in enumerate(coords):
            for i, x in enumerate(coords):
                w.writerow((i, j, x, y, 1, 1, .25, u[j, i]))
    total = 0
    residual = node = region = global_peak = cumulative = 0.
    # One call per step allows an independent audit of the unmodified CLI.
    for step in range(1, STEPS+1):
        run = subprocess.run([exe, "implicit", path, "1", str(DT), *(["N:0"]*4),
                              str(TOL), "2000", method], capture_output=True, text=True,
                             stdin=subprocess.DEVNULL, timeout=60, check=True)
        info = dict(pair.split("=") for pair in run.stderr.split())
        total += int(info["iterations"])
        rel = float(info["max_relative_residual"])
        if not 0 <= rel <= TOL:
            raise ValueError("failed linear solve")
        residual = max(residual, rel)
        old = u
        u = np.array([float(r["u"]) for r in csv.DictReader(run.stdout.splitlines())]).reshape(old.shape)
        if not np.isfinite(u).all():
            raise ValueError("non-finite temperature")
        path.write_text(run.stdout)
        defects = volume*(u.astype(np.longdouble)-old-.25*DT)
        for v, d in ((u, defects), (u.T, defects.T)):
            transfer = DT*np.diff(v.astype(np.longdouble), axis=1)*widths[:, None]/gaps
            d[:, :-1] -= transfer
            d[:, 1:] += transfer
        node = max(node, np.abs(defects).max())
        for axis in (0, 1):
            for half in np.split(defects, [n//2], axis=axis):
                region = max(region, abs(half.sum()))
        global_peak = max(global_peak, abs(defects.sum()))
        cumulative = max(cumulative, abs((volume*u).sum()-initial-.25*DT*step))
    error = np.abs(u-temperature(coords, STEPS*DT, variant)).max()
    if not (error < .003 and max(node, region, global_peak) < 1e-12 and cumulative < 1e-11):
        raise ValueError("temperature or heat gate failed")
    return u, dict(n=n, variant=variant, method=method, iterations=total, error=error,
                   residual=residual, node=node, region=region, global_peak=global_peak,
                   cumulative=cumulative)


def study(exe, path):
    for n in (24, 48):
        results = {(variant, method): solve(exe, path, n, variant, method)
                   for variant in ("original", "transpose", "symmetric")
                   for method in ("line-x", "line-y")}
        for (v, m), (u, record) in results.items():
            vt = {"original": "transpose", "transpose": "original", "symmetric": "symmetric"}[v]
            other = "line-y" if m == "line-x" else "line-x"
            delta = np.max(np.abs(u-results[vt, other][0].T))
            if not delta < 1e-9 or not np.max(np.abs(u-results[v, other][0])) < 1e-9:
                raise ValueError("line orientation mismatch")
            yield dict(**record, transpose_delta=delta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        args.out.write_text(table(list(study(args.exe.resolve(), Path(temp)/"input.csv"))))
