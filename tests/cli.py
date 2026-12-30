"""End-to-end checks against an independent, tiny Python reference."""
import csv
import math
import os
from pathlib import Path
import subprocess
import sys

build = Path(sys.argv[1]).resolve()
env = dict(os.environ, OMP_DYNAMIC="false", OMP_NUM_THREADS="4")
commands = [[build / "heat2d_solve"], [build / "heat2d_omp"],
            [build / "heat2d_solve", "--depth", "4"], [build / "heat2d_omp", "--local"],
            ["mpirun", "-n", "3", build / "heat2d_mpi"]]


if sys.argv[2:] == ["hybrid"]:
    env.update(OMP_NUM_THREADS="2", OMP_WAIT_POLICY="PASSIVE")
    hybrid = ["mpirun", "-n", "3", build / "heat2d_hybrid"]
    commands = [[*hybrid, "--threads", "2"]]
    commands += [[*hybrid, "--threads", "2", "--schedule", m] for m in (
        "local", "linear", "split", "overlap", "alternating", "weighted", "combined", "adaptive-v1", "adaptive-v2", "adaptive-v3", "adaptive-v3.1", "adaptive-v3.2", "adaptive-v3.3", "adaptive-once", "adaptive-block8", "adaptive")]
    block8 = ["--threads", "2", "--schedule", "adaptive-block8"]
    for opts, diagnostic in [([], "usage:"), (["--threads", "0"], "positive integer"),
                             (["--threads", "2", "--adjust-at", "8"], "requires --schedule"),
                             ([*block8, "--adjust-at"], "requires --schedule"),
                             ([*block8, "--adjust-at", "16,8"], "increasing adjustment steps"),
                             (["--threads", "2", "--simd"], "blocking exchange"),
                             (["--threads", "2", "--schedule", "oops"], "usage:"),
                             (["--threads", "2", "5", "2", "2", "1"], "more MPI ranks")]:
        bad = subprocess.run([*hybrid, *opts], env=env, timeout=20, capture_output=True,
                             text=True, stdin=subprocess.DEVNULL)
        if bad.returncode == 0 or diagnostic not in bad.stderr:
            raise ValueError(f"expected to reject hybrid options {opts}: {bad.stderr}")
    capped = subprocess.run([*commands[0], "13", "7", "5", "1"], timeout=20,
                            env=dict(env, OMP_THREAD_LIMIT="1"), text=True,
                            capture_output=True, stdin=subprocess.DEVNULL)
    if capped.returncode == 0 or "team size" not in capped.stderr:
        raise ValueError("a reduced OpenMP team must not produce benchmark data")


if sys.argv[2:] == ["simd"]:
    commands = [[build / "heat2d_solve", "--kernel", name] for name in
                ("scalar", "baseline", "auto256", "avx2", "blocked8", "avx2_blocked8", "auto256_blocked8")]


if sys.argv[2:] == ["omp_simd"]:
    commands = [[build / "heat2d_omp", flag] for flag in ("--simd", "--simd-local")]


if sys.argv[2:] == ["mpi_simd"]:
    commands = [["mpirun", "-n", "3", build / "heat2d_mpi", "--simd", "--exchange", v]
                for v in ("blocking", "immediate", "split", "overlap")]


def reference(mode, n, steps, dt):
    u = [[0.0] * (n + 1) for _ in range(n + 1)]
    for j in range(1, n):
        for i in range(1, n):
            if mode == "pulse":
                u[j][i] = float(i == j == n // 2)
            else:
                u[j][i] = math.sin(math.pi * i / n) * math.sin(math.pi * j / n)
    r = dt * n**2
    for _ in range(steps):
        v = [row[:] for row in u]
        for j in range(1, n):
            for i in range(1, n):
                neighbors = u[j][i-1] + u[j][i+1] + u[j-1][i] + u[j+1][i]
                v[j][i] = (1 - 4 * r) * u[j][i] + r * neighbors
        u = v
    return u


cases = [("pulse", 4, 1, 1/128), ("pulse", 9, 0, 0.001),
         ("sine", 9, 15, 0.001), ("pulse", 13, 8, 0.001),
         ("sine", 12, 11, 0.001), ("pulse", 14, 17, 0.001)]
checks = [(case, commands) for case in cases]
if sys.argv[2:] == ["hybrid"]:
    dynamic = [cmd for cmd in commands if cmd[-1].startswith("adaptive")]
    checks += [(("sine", 28, 577, 0.0001), dynamic), (("pulse", 26, 65, 0.0001), dynamic),
               (("sine", 27, 704, 0.0001), dynamic)]
for (mode, n, steps, dt), targets in checks:
    expected = reference(mode, n, steps, dt)
    for cmd in targets:
        args = [*cmd, mode, str(n), str(steps), str(dt)]
        out = subprocess.check_output(args, env=env, text=True, stdin=subprocess.DEVNULL, timeout=30)
        rows = list(csv.DictReader(out.splitlines()))
        if len(rows) != (n + 1)**2:
            raise ValueError(f"{cmd}: incomplete field")
        worst = 0
        for k, row in enumerate(rows):
            j, i = divmod(k, n + 1)
            delta = abs(float(row["u"]) - expected[j][i])
            if (i, j) != (int(row["i"]), int(row["j"])) or not delta <= 1e-12:
                raise ValueError(f"{cmd}: mismatch at {i},{j}")
            worst = max(worst, delta)
        print(" ".join(map(str, cmd)).split("/")[-1], mode, n, steps, "max_abs_diff", worst)

for cmd in commands:
    bad = subprocess.run([*cmd, "pulse", "4", "1", "0.02"], env=env, timeout=30,
                         text=True, capture_output=True, stdin=subprocess.DEVNULL)
    if bad.returncode == 0 or "unstable time step" not in bad.stderr:
        raise ValueError(f"{cmd}: expected to reject unstable step")
    print(" ".join(map(str, cmd)).split("/")[-1], "rejected unstable dt")
