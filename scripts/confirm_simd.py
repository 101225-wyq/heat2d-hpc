"""Longer, balanced confirmation for the six non-scalar candidates."""
import argparse
import csv
import os
from simd_run import instructions, metadata, output

from pathlib import Path


def collect(build, out, cpu):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    if cpu not in os.sched_getaffinity(0):
        raise ValueError("CPU not in allowed mask")
    os.sched_setaffinity(0, {cpu})
    output("cmake", "--build", build, "--target", "heat2d_worksets")
    info = metadata(build, cpu, ["heat2d_worksets"])
    code = "\n\n".join(instructions(build))
    out.mkdir(parents=True, exist_ok=False)
    (out / "instructions.txt").write_text(code + "\n")
    (out / "environment.txt").write_text(info)
    with (out / "timings.csv").open("x", newline="") as f:
        writer = None
        for n, count in [(3072, 24), (2048, 48), (1024, 192)]:
            print("confirm", n, count, flush=True)
            data = output(build / "heat2d_worksets", str(n), str(count), "6", "--confirm")
            reader = csv.DictReader(data.splitlines())
            if writer is None:
                writer = csv.DictWriter(f, reader.fieldnames, lineterminator="\n")
                writer.writeheader()
            writer.writerows(reader)
            f.flush()
    with (out / "environment.txt").open("a") as f:
        print("load after=", os.getloadavg(), file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--cpu", type=int, default=0)
    args = p.parse_args()
    collect(args.build, args.directory, args.cpu)
