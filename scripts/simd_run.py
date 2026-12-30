"""Collect one-core Heat2D measurements from a fresh Release build on Linux."""
import argparse
import csv
import hashlib
import os
import platform
import re
import shutil
import subprocess
from pathlib import Path

SIZES = (32, 128, 240, 320, 768, 1024, 1408, 1536, 2048, 3072)
NAMES = ("scalar", "baseline", "auto256", "avx2", "blocked8", "avx2_blocked8")
REPEATS = 5


def steps(n):
    # Similar update counts. Whole depth-8 groups for all sizes.
    return 8 * ((2**26 + 8*n*n - 1) // (8*n*n))


def output(*cmd):
    return subprocess.check_output(cmd, stdin=subprocess.DEVNULL, text=True)


def instructions(build):
    objects = {
        "scalar": "k_scalar.dir/src/simd/control",
        "baseline": "diffusion.dir/src/solver",
        "auto256": "k_auto256.dir/src/simd/control",
        "avx2": "k_avx2.dir/src/simd/avx2",
    }
    for variant, stem in objects.items():
        obj = build / "CMakeFiles" / (stem + ".cpp.o")
        asm = output("objdump", "-dC", obj)
        packed = [s.strip() for s in asm.splitlines() if re.search(r"\bv?(mul|add|sub)pd\b", s)]
        if "vfm" in asm or "zmm" in asm:
            raise ValueError(f"{variant}: unexpected contraction or vector width")
        if variant == "scalar":
            if packed or "mulsd" not in asm:
                raise ValueError("scalar control is not scalar")
            excerpt = [s.strip() for s in asm.splitlines() if "mulsd" in s][:2]
        else:
            width = "xmm" if variant == "baseline" else "ymm"
            excerpt = [s for s in packed if width in s][:9]
            if len(excerpt) != 9 or (variant == "baseline" and "ymm" in asm):
                raise ValueError(f"{variant}: unexpected vector code")
        yield variant + "\n" + "\n".join(excerpt)


def metadata(build, cpu, programs):
    revision = "local export"
    if Path(".git").exists() and shutil.which("git"):
        revision = output("git", "rev-parse", "HEAD").strip()
        revision += "\n" + output("git", "status", "--porcelain", "--", "src", "include",
                                  "cmake", "tools", "CMakeLists.txt", "scripts/simd_run.py")
    info = Path("/proc/cpuinfo").read_text().splitlines()
    cpu_name = next(x for x in info if x.startswith("model name"))
    if "avx2" not in next(x for x in info if x.startswith("flags")).split():
        raise RuntimeError("AVX2 required for the comparison")
    cache = Path(f"/sys/devices/system/cpu/cpu{cpu}/cache")
    lines = [revision, platform.release(), cpu_name, f"cpu={cpu} threads=1 ranks=1",
             f"load before={os.getloadavg()}"]
    for p in sorted(cache.glob("index*")):
        lines.append(" ".join((p / f).read_text().strip() for f in ("level", "type", "size")))
    commands = output("ninja", "-C", build, "-t", "commands", *programs)
    lines.append(output(commands.split()[0], "--version").splitlines()[0])
    lines += [line.replace(str(Path.cwd()), ".") for line in commands.splitlines() if " -c " in line]
    for name in programs:
        lines.append(f"{name} sha256={hashlib.sha256((build / name).read_bytes()).hexdigest()}")
    return "\n".join(lines) + "\n"


def collect(build, directory, cpu):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    if cpu not in os.sched_getaffinity(0):
        raise ValueError("CPU not in allowed mask")
    os.sched_setaffinity(0, {cpu})
    if os.sched_getaffinity(0) != {cpu}:
        raise RuntimeError("cannot pin process")
    programs = ["heat2d_worksets"]
    output("cmake", "--build", build, "--target", *programs)
    env = metadata(build, cpu, programs)
    code = "\n\n".join(instructions(build))
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "instructions.txt").write_text(code + "\n")
    (directory / "environment.txt").write_text(env)
    with (directory / "timings.csv").open("x", newline="") as dest:
        writer = None
        for n in SIZES:
            print("workset", n, "steps", steps(n), flush=True)
            raw = output(build / "heat2d_worksets", str(n), str(steps(n)), str(REPEATS))
            reader = csv.DictReader(raw.splitlines())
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
