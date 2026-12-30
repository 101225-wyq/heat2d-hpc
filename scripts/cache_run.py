"""Run the fixed Heat2D cache experiments on a quiet Linux host."""
import argparse
import csv
import os
from pathlib import Path
import platform
import subprocess
import shutil


def physical_cpus():
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        p = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list")
        cores.setdefault(p.read_text().strip(), cpu)
    if len(cores) < 16:
        raise ValueError("the full experiment requires 16 distinct cores")
    return list(cores.values())[:16]


def collect(build, directory, counters):
    cpus = physical_cpus()
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected a Release build")
    if "no work to do" not in subprocess.check_output(["ninja", "-C", build, "-n"], text=True):
        raise ValueError("rebuild all targets before collecting measurements")
    directory.mkdir(parents=True, exist_ok=False)
    meta = directory / "environment.txt"
    cpu_name = next(s for s in Path("/proc/cpuinfo").read_text().splitlines() if s.startswith("model name"))
    with meta.open("w") as f:
        print(platform.release(), cpu_name, f"one vCPU per core: {cpus}", "load before:",
              os.getloadavg(), sep="\n", file=f)
        f.flush()
        if Path(".git").exists() and shutil.which("git"):
            subprocess.run(["git", "rev-parse", "HEAD"], stdout=f, check=True)
            subprocess.run(["git", "status", "--short", "--", "src", "include", "tools",
                            "scripts", "CMakeLists.txt"], stdout=f, check=True)
        else:
            print("No local Git revision, record archive version separately", file=f, flush=True)
        subprocess.run(["g++", "--version"], stdout=f, check=True)
        for line in subprocess.check_output(["ninja", "-C", build, "-t", "commands"], text=True).splitlines():
            if " -c " in line and any(f"/{s}.cpp" in line for s in
                                      ("compare", "blocked", "solver", "openmp", "triad", "cache_probe")):
                print(line.replace(str(Path.cwd()), "."), file=f)

    def run(target, threads, *args):
        selected = cpus[:threads]
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="false",
                   OMP_PROC_BIND="close", OMP_PLACES=",".join("{%d}" % c for c in selected),
                   OMP_DISPLAY_AFFINITY="true", OMP_AFFINITY_FORMAT="thread=%n cpus=%A")
        cmd = ["taskset", "-c", ",".join(map(str, selected)), build / target, *map(str, args)]
        print(target, threads, *args, flush=True)
        result = subprocess.run(cmd, stdin=subprocess.DEVNULL, text=True, env=env,
                                capture_output=True, timeout=180)
        with (directory / "affinity.log").open("a") as log:
            print(target, threads, *args, file=log)
            log.write(result.stderr)
        if result.returncode:
            raise RuntimeError(result.stderr)
        if threads > 1:
            expected = {f"thread={i} cpus={cpu}" for i, cpu in enumerate(selected)}
            if set(result.stderr.splitlines()) != expected:
                raise RuntimeError("OpenMP affinity mismatch, see affinity.log")
        rows = list(csv.DictReader(result.stdout.splitlines()))
        if not rows or any(int(r.get("threads", 1)) != threads or
                           not 0 <= float(r["max_abs_diff"]) <= 1e-12 for r in rows):
            raise ValueError("empty samples, wrong team size or wrong field")
        return rows

    def save(name, rows):
        with (directory / name).open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    timings, triad = [], []
    for n in (1024, 2048):
        timings.extend(run("heat2d_compare", 1, "serial", n, 60, 5))
        for p in (1, 2, 4, 8, 16):
            timings.extend(run("heat2d_compare", p, "omp", n, 60, 5))
    save("timing.csv", timings)
    for p in (1, 2, 4, 8, 16):
        triad.extend(run("heat2d_triad", p, 8388608, 16, 5))
    save("triad.csv", triad)
    with meta.open("a") as f:
        print("load after timing:", os.getloadavg(), file=f)

    if counters:
        data = []
        for n in (1024, 2048):
            for k in range(5):
                for depth in ((0, 4) if k % 2 == 0 else (4, 0)):
                    row, = run("cache_probe", 1, n, 60, depth)
                    data.append(dict(repeat=k + 1, **row))
        save("counters.csv", data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--counters", action="store_true")
    args = parser.parse_args()
    collect(args.build, args.directory, args.counters)
