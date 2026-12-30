"""Measure single-thread FP64 register arithmetic and matched two-buffer streams."""
import argparse
import csv
import os
from pathlib import Path
from simd_run import SIZES, REPEATS, metadata, output


def experiments():
    yield "compute", 40, 20_000_000
    for n in SIZES:
        count = (n + 2)**2
        yield "stream", count, (2**27 + count - 1) // count


def check_instructions(build):
    obj = build / "CMakeFiles/heat2d_roof.dir/tools/roof_cal.cpp.o"
    asm = output("objdump", "-dC", obj)
    packed = [line.strip() for line in asm.splitlines()
              if "%ymm" in line and ("vmulpd" in line or "vaddpd" in line)]
    mul = sum("vmulpd" in line and "(" not in line for line in packed)
    add = sum("vaddpd" in line and "(" not in line for line in packed)
    if mul != 10 or add < 10 or len(packed) < 21 or "vfm" in asm:
        raise RuntimeError("check generated register arithmetic and stream loop")
    return "\n".join(packed) + "\n"


def collect(build, directory, cpu):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    if cpu not in os.sched_getaffinity(0):
        raise ValueError("CPU not in allowed mask")
    os.sched_setaffinity(0, {cpu})
    output("cmake", "--build", build, "--target", "heat2d_roof")
    env = metadata(build, cpu, ["heat2d_roof"])
    code = check_instructions(build)
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "environment.txt").write_text(env)
    (directory / "instructions.txt").write_text(code)
    with (directory / "timings.csv").open("x", newline="") as dest:
        writer = None
        for mode, count, passes in experiments():
            print(mode, count, passes, flush=True)
            data = output(build / "heat2d_roof", mode, str(count), str(passes), str(REPEATS))
            reader = csv.DictReader(data.splitlines())
            if writer is None:
                writer = csv.DictWriter(dest, reader.fieldnames, lineterminator="\n")
                writer.writeheader()
            writer.writerows(reader)
            dest.flush()
    with (directory / "environment.txt").open("a") as dest:
        print("load after=", os.getloadavg(), file=dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--cpu", type=int, default=0)
    args = parser.parse_args()
    collect(args.build, args.directory, args.cpu)
