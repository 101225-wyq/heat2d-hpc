"""Check both MPI time levels and the heat eigenmode against serial output."""
import argparse
import csv
import subprocess
from pathlib import Path


def checked(*cmd):
    return subprocess.check_output(cmd, stdin=subprocess.DEVNULL, text=True, timeout=90)


def check(build, overlap=False):
    baseline = checked(build / "heat2d_solve", "--kernel", "scalar", "verify")
    for p in (1, 2, 3, 4, 8, 16):
        launch = ["mpirun", "--bind-to", "none", "-n", str(p)]
        print(checked(*launch, build / "mpi_fields").strip(), flush=True)
        modes = [[], ["--simd"]]
        if overlap:
            modes = [flags + ["--exchange", name] for flags in modes
                     for name in ("blocking", "immediate", "split", "overlap")]
        for mode in modes:
            data = checked(*launch, build / "heat2d_mpi", *mode, "verify")
            expected = list(csv.DictReader(baseline.splitlines()))
            if p == 16:
                # 16 intervals have only 15 interior rows.
                expected = expected[1:]
                expected[0]["order"] = ""
            if list(csv.DictReader(data.splitlines())) != expected:
                raise ValueError(f"MPI convergence differs: {p} ranks, {mode}")
            print(p, "ranks", " ".join(mode) or "default", len(expected),
                  "grids matched scalar", "last order", expected[-1]["order"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--overlap", action="store_true", help="verify all halo exchange modes")
    args = parser.parse_args()
    check(args.build, args.overlap)
