"""Guard against incomplete builds and silent fallback to a single worker."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

EXAMPLES = Path(__file__).resolve().parents[1]/"scripts/examples.py"


def invoke(*args, reject=None, **env):
    result = subprocess.run(args, stdin=subprocess.DEVNULL, text=True, capture_output=True,
                            timeout=120, env=dict(os.environ, **env))
    if reject is None:
        result.check_returncode()
    elif result.returncode <= 0 or reject not in result.stderr or "Traceback" in result.stderr:
        raise ValueError(f"expected a clean failure containing {reject!r}, got {result}")
    return result.stdout


def check(build, launcher, tmp):
    cli = (sys.executable, "-B", EXAMPLES, "--build")
    parallel = (*cli, build, "--parallel", "--mpiexec")
    invoke(*cli, tmp, reject="heat2d_solve, heat2d_material")
    for name in ("heat2d_solve", "heat2d_material"):
        (tmp/name).symlink_to(build/name)
    invoke(*cli, tmp, "--parallel", reject="heat2d_bench, heat2d_mpi")
    invoke(*parallel, tmp/"missing", reject="MPI launcher not found")
    invoke(*parallel, launcher, OMP_THREAD_LIMIT="1", reject="OpenMP team size does not match")

    mpi = build/"heat2d_mpi"
    trial = ("16", "10", "4", "1")
    expected = "repeat,seconds,max_abs_diff"
    # Preserve the legacy invocation and exercise an option combination.
    for flags in ((), ("--exchange", "overlap", "--require-ranks", "2")):
        table = invoke(launcher, "-n", "2", mpi, *flags, *trial).splitlines()
        if len(table) != 2 or table[0] != expected:
            raise ValueError(f"unexpected benchmark format {table!r}")
        index, seconds, diff = map(float, table[1].split(","))
        if not (index == 1 and 0 < seconds < float("inf") and 0 <= diff <= 1e-12):
            raise ValueError(f"invalid timing or serial mismatch {table!r}")
    out = invoke(launcher, "-n", "2", mpi, "--require-ranks", "3", *trial,
                 reject="requested 3 but MPI_COMM_WORLD has 2")
    if expected in out:
        raise ValueError("rank mismatch reached the timed benchmark")

    # Simulate a launcher that accepts -n 2 but drops it and runs a singleton.
    single = tmp/"singleton"
    single.write_text('#!/bin/sh\nshift 2\nexec "$@"\n')
    single.chmod(0o700)
    out = invoke(*parallel, single, reject="requested 2 but MPI_COMM_WORLD has 1")
    if "MPI    |" in out:
        raise ValueError("singleton reported as a two-rank timing")
    print("Example checks | 2 valid CSV runs | 6 invalid setups rejected")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    args = parser.parse_args()
    directory = args.build.resolve()
    with TemporaryDirectory(dir=directory) as work:
        check(directory, args.mpiexec, Path(work))
