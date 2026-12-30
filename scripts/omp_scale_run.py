"""Run the fixed Heat2D OpenMP scaling protocol under Linux with GCC/libgomp."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess

from simd_run import metadata, output, instructions

WORK = {1024: 192, 2048: 48, 3072: 24}
TEAMS = (1, 2, 4, 8, 16, 32)
PARALLEL = ("omp", "local", "simd", "simd_local", "stream")
SERIAL = ("auto256", "auto256_blocked8")
FIELDS = "n steps threads cpus variant repeat position seconds max_abs_diff".split()
PROGRAM = "heat2d_omp_scale"


def topology():
    groups = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        base = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        key = (base / "thread_siblings_list").read_text().strip()
        groups.setdefault(key, []).append(cpu)
    return list(groups.values())


def plan(groups, confirm=False):
    # One logical CPU per core, then SMT siblings. This experiment specifically
    # tests 16 visible cores and two hardware threads per core.
    if len(groups) < 16 or any(len(group) < 2 for group in groups[:16]):
        raise ValueError("full protocol requires 16 visible cores with two siblings each")
    cores = groups[:16]
    order = [int(f"{i:04b}"[::-1], 2) for i in range(16)]
    spread = [cores[i][lane] for lane in range(2) for i in order]
    close = [core[0] for core in cores]
    for i, (n, steps) in enumerate(WORK.items()):
        if confirm:
            steps *= 2
        yield n, steps, "serial", spread[:1]
        teams = (8, 16, 32) if confirm else TEAMS
        for p in (teams if i % 2 == int(confirm) else reversed(teams)):
            yield n, steps, "spread", spread[:p]
            if not confirm and p in (4, 8):
                yield n, steps, "close", close[:p]


def assembly(build):
    lines = list(instructions(build))
    for stem, width, op, required in (
        ("diffusion_omp.dir/src/openmp", "xmm", "mulpd", 4),
        ("omp_wide.dir/src/simd/openmp", "ymm", "vmulpd", 4),
        ("heat2d_omp_scale.dir/tools/omp_stream", "ymm", "vaddpd", 1),
    ):
        asm = output("objdump", "-dC", build / "CMakeFiles" / (stem + ".cpp.o"))
        found = [line.strip() for line in asm.splitlines()
                 if re.search(rf"\b{op}\b", line) and width in line]
        if (len(found) < required or "vfm" in asm or "zmm" in asm or
                (width == "xmm" and "ymm" in asm)):
            raise ValueError(f"unexpected instruction mix in {stem}")
        lines.append(stem + "\n" + "\n".join(found))
    return "\n\n".join(lines) + "\n"


def run(build, n, steps, placement, cpus):
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_"))}
    env.update(OMP_NUM_THREADS=str(len(cpus)), OMP_DYNAMIC="false", OMP_PROC_BIND="close",
               OMP_PLACES=",".join("{%d}" % c for c in cpus), GOMP_SPINCOUNT="300000")
    serial = placement == "serial"
    data = subprocess.check_output([build / PROGRAM, str(n), str(steps), str(len(cpus)),
                                    "serial" if serial else "parallel"],
                                   text=True, env=env, stdin=subprocess.DEVNULL, timeout=180)
    raw = csv.DictReader(data.splitlines())
    rows = list(raw)
    if (raw.fieldnames != FIELDS or len(rows) != 5 * len(SERIAL if serial else PARALLEL)
            or any(r["cpus"] != "|".join(map(str, cpus)) for r in rows)):
        raise ValueError(f"unexpected placement or records in {n} {placement} {cpus}")
    return rows


def collect(build, directory, power, confirm):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    output("cmake", "--build", build, "--target", PROGRAM)
    groups = topology()
    runs = list(plan(groups, confirm))
    env = metadata(build, groups[0][0], [PROGRAM])
    env = env.replace(f"cpu={groups[0][0]} threads=1 ranks=1", "ranks=1 threads and CPUs in timings.csv")
    env += ("OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=explicit GOMP_SPINCOUNT=300000\n"
            f"host power plan={power}\n")
    code = assembly(build)
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "instructions.txt").write_text(code)
    (directory / "environment.txt").write_text(env)
    (directory / "siblings.json").write_text(json.dumps(groups) + "\n")
    with (directory / "timings.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, ["placement", *FIELDS], lineterminator="\n")
        writer.writeheader()
        for n, steps, placement, cpus in runs:
            print(n, steps, placement, len(cpus), flush=True)
            for r in run(build, n, steps, placement, cpus):
                writer.writerow(dict(placement=placement, **r))
            f.flush()
    with (directory / "environment.txt").open("a") as f:
        print("load after=", os.getloadavg(), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--confirm", action="store_true")
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    collect(args.build, args.directory, args.power, args.confirm)
