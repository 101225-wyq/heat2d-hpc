"""Use the Windows interop pipe to bound clock offset; exercise one guest CPU at a time."""
import argparse
import csv
from contextlib import contextmanager
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from mixed_irq_run import CPUS, idle_window, run

CLOCK = "phase sent_ns host_ns received_ns".split()
PINS = "cpu start_ns end_ns thread_ns".split()
COMMAND = """Add-Type -TypeDefinition 'using System; using System.Runtime.InteropServices; public static class Clock81 { [DllImport("kernel32.dll")] public static extern void GetSystemTimePreciseAsFileTime(out long stamp); }'
[long]$stamp=0
while ($null -ne [Console]::ReadLine()) {
    [Clock81]::GetSystemTimePreciseAsFileTime([ref]$stamp)
    [Console]::WriteLine(($stamp-116444736000000000)*100)
}"""


def sync(p, out, phase):
    for _ in range(25):
        before = time.time_ns()
        p.stdin.write("go\n")
        p.stdin.flush()
        answer = p.stdout.readline()
        after = time.time_ns()
        out.writerow([phase, before, int(answer), after])


def exercise(directory):
    with (directory/"pins.csv").open("x", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(PINS)
        original = os.sched_getaffinity(0)
        try:
            for cpu in CPUS:
                os.sched_setaffinity(0, {cpu})
                time.sleep(.12)
                start = time.time_ns()
                cpu0 = time.thread_time_ns()
                while time.time_ns()-start < 400_000_000:
                    pass
                elapsed = time.thread_time_ns()-cpu0
                out.writerow([cpu, start, time.time_ns(), elapsed])
        finally:
            os.sched_setaffinity(0, original)
    time.sleep(.2)


def windows(path):
    return subprocess.check_output(["wslpath", "-w", path.resolve()], text=True).strip()


@contextmanager
def collect(interval, save=None):
    shell = ["pwsh.exe", "-NoProfile", "-NonInteractive"]
    folder = subprocess.check_output(shell+["-Command", "[IO.Path]::GetTempPath()"],
                                     text=True).strip()
    temp = subprocess.check_output(["wslpath", "-u", folder], text=True).strip()
    # Windows-local output avoids creating extra guest interrupts on each sample.
    dst = Path(tempfile.mkdtemp(prefix="heat2d-", dir=temp))
    raw, stop = dst/"host.csv", dst/"stop"
    local = dst/"mixed_host.ps1"
    shutil.copyfile(Path(__file__).with_name(local.name), local)
    script = windows(local)
    start = shell+["-File", script, "-OutputCsv", windows(raw), "-StopFile",
                   windows(stop), "-IntervalMs", str(interval), "-MaxSeconds", "420"]
    print("Host output", dst, flush=True)
    with subprocess.Popen(start, stdin=subprocess.DEVNULL) as host:
        try:
            for _ in range(250):
                if raw.exists() or host.poll() is not None:
                    break
                time.sleep(.1)
            if not raw.exists() or host.poll() is not None:
                raise RuntimeError("Windows host collector failed to start")
            time.sleep(.4)
            yield host, raw
        finally:
            stop.touch()
            host.wait(timeout=30)
    if host.returncode:
        raise RuntimeError(f"host error {host.returncode}")
    if save is not None:
        with raw.open("rb") as src, gzip.open(save,"xb",compresslevel=4) as f:
            shutil.copyfileobj(src,f)
    local.unlink()
    raw.unlink()
    stop.unlink()
    dst.rmdir()


def campaign(build, root, interval, pilot):
    root.mkdir(parents=True, exist_ok=True)
    if any((root/x).exists() for x in ("host.csv.gz", "sync.csv", "pins.csv")):
        raise FileExistsError("refusing to overwrite host measurements")
    shell = ["pwsh.exe", "-NoProfile", "-NonInteractive"]
    with collect(interval, root/"host.csv.gz") as (host, _):
        with (root/"sync.csv").open("x", newline="") as f, subprocess.Popen(
                shell+["-Command", COMMAND], stdin=subprocess.PIPE,
                stdout=subprocess.PIPE, text=True) as p:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(CLOCK)
            sync(p, out, "begin")
            idle_window(CPUS)
            sync(p, out, "pins")
            exercise(root)
            phases = ["control"] if pilot else ["control", "profile", "replica"]
            for phase in phases:
                sync(p, out, phase)
                f.flush()
                run(build, root/phase, phase, lambda job: sync(p, out, job))
                if host.poll() is not None:
                    raise RuntimeError("Windows host collector stopped early")
            sync(p, out, "end")
            p.stdin.close()
            if p.wait(timeout=15):
                raise RuntimeError("clock calibration failed")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("--interval", type=int, default=5)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    campaign(args.build, args.root, args.interval, args.pilot)
