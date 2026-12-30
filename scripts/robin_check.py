"""Independent control-volume and CLI checks. Requires NumPy, plotting is optional."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np
from robin_spectrum import assemble, main as spectrum


def solve(binary, n, steps, dt, initial, faces):
    command = [binary, "uniform", *map(str, (n, steps, dt, initial))]
    command.extend(str(v) for pair in faces for v in pair)
    result = subprocess.check_output(command, text=True)
    rows = csv.reader(result.splitlines())
    if next(rows) != ["i", "j", "u"]:
        raise ValueError("unexpected field header")
    field = np.full((n+1, n+1), np.nan)
    for i, j, value in rows:
        i, j = int(i), int(j)
        if not (0 <= i <= n and 0 <= j <= n and np.isnan(field[j, i])):
            raise ValueError("duplicate or out-of-bounds node")
        field[j, i] = float(value)
    if not np.isfinite(field).all():
        raise ValueError("bad field or missing nodes")
    return field


def compare(binary, n, steps, initial, faces):
    # Assemble a symmetric conductance matrix and external loads by face area.
    # There is no ghost point in this reference calculation.
    h, env = np.array(faces, dtype=float).T
    mass, matrix = assemble(n, n, 1/n, 1/n, 1, 1, h)
    dt = float(subprocess.check_output([binary, "limit", str(n), *map(str,h)], text=True))
    np.testing.assert_allclose(dt, np.min(mass/np.diag(matrix)), rtol=1e-14, atol=0)
    source = np.zeros((n+1, n+1))
    width = np.full(n+1, 1/n)
    width[[0,-1]] /= 2
    for face, load in zip((source[:,0], source[:,-1], source[0,:], source[-1,:]),
                          h*env, strict=True):
        face += load*width
    u = np.full(mass.size, initial, dtype=float)
    initial_energy = mass @ u
    heat_in = 0.
    for _ in range(steps):
        # Evaluate the heat input from the old surface temperatures.
        field = u.reshape(source.shape)
        for face, coeff, ambient in zip((field[:,0], field[:,-1], field[0,:], field[-1,:]),
                                        h, env, strict=True):
            heat_in += dt*coeff*(width @ (ambient-face))
        u += dt*(source.ravel()-matrix @ u)/mass
    actual = solve(binary,n,steps,dt,initial,faces).ravel()
    error = np.max(np.abs(actual-u))
    residual = abs(mass @ actual-initial_energy-heat_in)
    if not (error < 1e-11 and residual < 1e-11):
        raise ValueError(f"field or balance mismatch: {error} {residual}")
    # The printed time-step limit can be used directly. One ULP higher must fail.
    bad = [binary,"uniform",str(n),"1",str(float(np.nextafter(dt,np.inf))),str(initial)]
    bad.extend(str(v) for pair in faces for v in pair)
    result = subprocess.run(bad,text=True,capture_output=True)
    if result.returncode==0 or result.stdout or "dt <=" not in result.stderr:
        raise ValueError("failed to reject step above the reported limit")
    return n,steps,dt,initial,error,residual


def check(build, output):
    output.mkdir(parents=True, exist_ok=True)
    binary = build/"heat2d_robin"
    spectrum(output)
    for name, cmd in (("convergence",[binary,"verify"]),("balance",[build/"robin_balance"])):
        (output/(name+".csv")).write_bytes(subprocess.check_output(cmd))
    with (output/"balance.csv").open() as f, (output/"spectrum.csv").open() as s:
        for a,b in zip(csv.DictReader(f),csv.DictReader(s),strict=True):
            if a["case"] != b["case"]:
                raise ValueError("unmatched benchmark cases")
            np.testing.assert_allclose(float(a["dt"]),float(b["dt_monotone"]),rtol=1e-11,atol=0)
    tests = [
        (2,1,20,[(2,0),(0,0),(2,10),(0,0)]),
        (5,0,70,[(1,0),(0,5),(10,8),(2,25)]),
        (7,37,40,[(1,80),(6,5),(3,15),(2,50)]),
        (8,123,-5,[(50,-20),(0,0),(35,25),(0,9)]),
        (6,200,10,[(0,1),(0,2),(0,3),(0,4)]),
        (9,50,30,[(2,30),(5,30),(9,30),(3,30)]),
    ]
    with (output/"independent.csv").open("w", newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow("N steps dt initial max_field_error energy_residual".split())
        for spec in tests:
            writer.writerow(compare(binary,*spec))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plot",action="store_true")
    args = parser.parse_args()
    check(args.build,args.output)
    if args.plot:
        from robin_plot import plot
        plot(args.build/"heat2d_robin",args.output,solve)
