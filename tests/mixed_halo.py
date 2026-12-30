"""Negative control: compile a temporary MPI driver that omits side columns."""
import argparse
import csv
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def shortened_driver(build, tmp):
    # Change only the four send/receive spans. Compile in the temporary
    # directory so the production headers and executables stay untouched.
    src = ROOT/"src"
    header = (src/"mpi_domain.hpp").read_text()
    span = ", cols, MPI_DOUBLE, part."
    if header.count(span) != 4:
        raise RuntimeError("review the halo probe against the current exchange code")
    (tmp/"mpi_domain.hpp").write_text(header.replace(span, " + 1, cols-2, MPI_DOUBLE, part."))
    shutil.copyfile(src/"mixed_mpi.cpp", tmp/"mixed_mpi.cpp")
    exe = tmp/"short_rows"
    subprocess.run(["mpicxx", "-std=c++17", "-O2", "-ffp-contract=off", "-DOMPI_SKIP_MPICXX",
                    "-DHEAT2D_MIXED_MPI", "-I", ROOT/"include", "-I", src, src/"mixed_cli.cpp",
                    tmp/"mixed_mpi.cpp", build/"libdiffusion.a", build/"libgrid.a", "-o", exe],
                   check=True)
    return exe


def read(command, faces):
    cmd = [*command, "uniform", "2", "1", "0.03125", "20", *faces]
    text = subprocess.check_output(cmd, text=True, timeout=30)
    return [float(row["u"]) for row in csv.DictReader(text.splitlines())]


def probe(build, tmp):
    broken = shortened_driver(build, tmp)
    print("case,i,j,serial,full_row,missing_sides,delta")
    for case, faces in [("DDDD", ["D:20"]*4),
                        ("DRNR", ["D:40", "R:2:0", "N:4", "R:2:10"])]:
        serial = read([build/"heat2d_mixed"], faces)
        full = read(["mpirun", "-n", "3", build/"heat2d_mixed_mpi"], faces)
        short = read(["mpirun", "-n", "3", broken], faces)
        if len(serial) != 9 or full != serial or len(short) != 9:
            raise ValueError("production solver mismatch")
        for p in range(9):
            i, j = p%3, p//3
            diff = short[p]-serial[p]
            if diff != (-5 if case == "DRNR" and i == 2 else 0):
                raise ValueError("unexpected location or size of the injected error")
            print(f"{case},{i},{j},{serial[p]},{full[p]},{short[p]},{diff}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        probe(args.build.resolve(), Path(tmp))
