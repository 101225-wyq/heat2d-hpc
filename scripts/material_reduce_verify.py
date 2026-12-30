"""Collect MPI policy checks, compare each table with the verified serial/parallel study."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from direction_report import read, table
from material_reduce_run import POLICIES

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT/"evidence/material-parallel"


def verify(build, out, policies=POLICIES, jobs=1):
    def check(policy):
        for count in range(1, 6):
            cmd = ["mpiexec", "--bind-to", "none", "-n", str(count), build/"material_mpi_tests",
                   "--policy", policy]
            result = subprocess.run(cmd, capture_output=True, stdin=subprocess.DEVNULL, timeout=90, check=True)
            (out/f"{policy}-{count}.csv").write_bytes(result.stdout)
            (out/f"{policy}-{count}.err").write_bytes(result.stderr)
        with (out/f"{policy}-scale.csv").open("wb") as f:
            subprocess.run(["mpiexec", "--bind-to", "none", "-n", "4", build/"material_mpi_tests",
                            "--policy", policy, "--scale"], stdin=subprocess.DEVNULL,
                           stdout=f, timeout=600, check=True)
        subprocess.run([sys.executable, "-B", ROOT/"scripts/material_interface.py", "--build", build,
                        "--policy", policy, "--out", out/f"{policy}-interface.csv"], check=True)

    # Jobs have disjoint output files. Never run validation beside timing.
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(check, policies))


def reference(policies=POLICIES):
    for policy in policies:
        for name in ("balance", "scale", "interface"):
            rows = read(REFERENCE/(name+".csv"))
            if name != "interface":
                rows = [r for r in rows if r["backend"] == "mpi"]
            yield policy, name, rows


def collect(src, out, policies=POLICIES):
    output = {"balance": [], "scale": [], "interface": []}
    for policy, name, expected in reference(policies):
        if name == "balance":
            actual = []
            for count in range(1, 6):
                log = (src/f"{policy}-{count}.err").read_text()
                if policy == "operator" and f"operator workers={count} pairs=10 max_current=0 max_previous=0" not in log:
                    raise ValueError("operator lifetime and replacement checks")
                if f"mpi workers={count} pairs=1426 max_current=0 max_previous=0" not in log:
                    raise ValueError("two-layer comparison")
                actual.extend(read(src/f"{policy}-{count}.csv"))
        else:
            actual = read(src/f"{policy}-{name}.csv")
        if actual != expected:
            raise ValueError(f"{policy} {name} differs from archived reference")
        output[name].extend(dict(policy=policy, **r) for r in actual)
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in output.items():
        (out/(name+".csv")).write_bytes(table(rows).encode())


def validate(data, policies=POLICIES):
    for policy, name, expected in reference(policies):
        all_rows = read(data/(name+".csv"))
        if len(all_rows) != len(policies)*len(expected) or [
                r for r in all_rows if r["policy"] == policy] != [dict(policy=policy, **r) for r in expected]:
            raise ValueError(f"{policy} {name} reference mismatch")
    return {(int(r["n"]), r["layout"]): float(r["dt"]) for r in read(data/"scale.csv")}


def main(policies=POLICIES):
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--build", type=Path)
    source.add_argument("--collect", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jobs", type=int, choices=range(1, 5), default=1)
    args = p.parse_args()
    if args.build:
        with TemporaryDirectory() as directory:
            verify(args.build.resolve(), Path(directory), policies, args.jobs)
            collect(Path(directory), args.out, policies)
    else:
        collect(args.collect, args.out, policies)
    validate(args.out, policies)
    print(f"{len(policies)} policies x (5 rank counts, 6 scale cases, 18 analytic walls) match archived references")


if __name__ == "__main__":
    main()
