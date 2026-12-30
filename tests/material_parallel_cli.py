"""Compare serial CSVs byte for byte with an OpenMP or mpiexec command."""
import csv
from math import inf, nextafter
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).resolve().parents[1]/"examples"/"two_layer.csv"


def invoke(command, *args, reject=None):
    run = subprocess.run([*command, *map(str, args)], stdin=subprocess.DEVNULL,
                         capture_output=True, timeout=15)
    if reject is not None:
        messages = (reject,) if isinstance(reject, bytes) else reject
        if run.returncode <= 0 or run.stdout or not any(msg in run.stderr for msg in messages):
            raise ValueError(f"bad rejection for {args}: {run.returncode}, {run.stderr!r}")
    elif run.returncode or not run.stdout:
        raise ValueError(f"failed {args}: {run.stderr!r}")
    return run.stdout


def custom(path, bad=False):
    # With 3 ranks, the 7 physical rows split 3+2+2. The first cut is
    # entirely heterogeneous. The second intersects a material corner.
    x = (0, .06, .24, .45, .51, .67, .81, 1)
    y = (0, .08, .21, .32, .5, .73, 1)
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("i", "j", "x", "y", "k", "capacity", "source", "u"))
        for j, yy in enumerate(y):
            for i, xx in enumerate(x):
                k, c, q = (12, 2, 7) if j >= 3 and (j < 5 or i < 4) else (1, 3, -2)
                if bad and (i, j) == (6, 5):
                    c = 0
                writer.writerow((i, j, xx, yy, k, c, q, 20 + i - 2*j))


def test(serial, parallel, directory):
    def compare(*args):
        reference = invoke(serial, *args)
        actual = invoke(parallel, *args)
        if reference != actual:
            raise ValueError(f"CSV differs from serial for {args}")
        return actual

    grid, restart = directory/"mesh.csv", directory/"restart.csv"
    custom(grid)
    walls = ("D:30", "R:2:7", "N:-1", "R:3:35")
    for path, bc in ((SOURCE, ("D:100", "D:20", "N:0", "N:0")), (grid, walls)):
        dt = float(compare("limit", path, *bc))
        compare("solve", path, 0, dt, *bc)
        direct = compare("solve", path, 37, dt, *bc)
        restart.write_bytes(compare("solve", path, 11, dt, *bc))
        if compare("solve", restart, 26, dt, *bc) != direct:
            raise ValueError("11+26 restart differs from 37 uninterrupted steps")

    invoke(parallel, "implicit", grid, 1, dt, *walls, reject=b"implicit is serial only")
    invoke(parallel, "solve", grid, 1, nextafter(dt, inf), *walls, reject=b"material")
    invoke(parallel, "solve", directory/"absent.csv", 1, dt, *walls, reject=b"cannot open material CSV")
    custom(grid, bad=True)
    invoke(parallel, "solve", grid, 1, dt, *walls, reject=(b"capacity", b"material"))
    grid.write_text("wrong,header\n")
    invoke(parallel, "limit", grid, *walls, reject=b"expected i,j,x,y,k,capacity,source,u")
    print("10 bytewise comparisons, 2 restarts and 5 rejections passed")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit("expected SERIAL_EXECUTABLE PARALLEL_COMMAND ...")
    with TemporaryDirectory() as temp:
        test(sys.argv[1:2], sys.argv[2:], Path(temp))
