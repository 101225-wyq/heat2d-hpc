"""Live uneven-slab checks for independent batch inputs, timing and failure paths."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import CLOCK_MONOTONIC, clock_gettime_ns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from hybrid import launch
from stability_run import placement

NX, NY = 4094, 513
LAYER = (NX+2)*(NY+2)*8


def inspect_refs(refs):
    layers = set()
    for case in range(1, 7):
        with (refs/f"{NX}x{NY}-{case}.bin").open("rb") as src:
            for step in (96, 95):
                data = src.read(LAYER)
                if len(data)!=LAYER:
                    raise ValueError(f"case {case} step {step} incomplete")
                layers.add(sha256(data).digest())
            if src.read(1):
                raise ValueError("extra serial data")
    if len(layers)!=12:
        raise ValueError("expected distinct inputs and both time layers")


def verify(cpus, cmd, first, count):
    start = clock_gettime_ns(CLOCK_MONOTONIC)
    output = launch(cpus, 4, 2, [*cmd, str(first), str(count)])
    end = clock_gettime_ns(CLOCK_MONOTONIC)
    rows = csv.reader(output.splitlines())
    job = next(rows, [])
    if (len(job)!=18 or job[0]!="job" or list(map(int, job[1:6]))!=[NX, NY, 96, first, count]
            or list(map(int, job[10:]))!=cpus):
        raise ValueError("unexpected job or CPU placement")
    times = [start, *map(int, job[6:9])]
    for case in range(first, first+count):
        row = next(rows, [])
        if (len(row)!=8 or row[:2]!=["case", str(case)] or not float(row[6])==float(row[7])==0):
            raise ValueError(f"missing, reordered or inaccurate case {case}")
        times.extend(map(int, row[2:6]))
    times.extend((int(job[9]), end))
    if next(rows, None) is not None or any(a>=b for a,b in zip(times, times[1:])):
        raise ValueError("extra rows or invalid phase boundaries")


def reject(cpus, cmd, first, count, reason):
    try:
        launch(cpus, 4, 2, [*cmd, str(first), str(count)])
    except RuntimeError as exc:
        if reason not in str(exc):
            raise
    else:
        raise ValueError(f"expected rejection for {reason}")


def check(build):
    cpus = placement("front")
    with TemporaryDirectory(dir=build) as tmp:
        refs = Path(tmp)/"refs"
        cmd = [build/"hybrid_batch", str(NX), str(NY), refs]
        subprocess.run([*cmd, "reference"], check=True, stdin=subprocess.DEVNULL, timeout=180)
        inspect_refs(refs)
        verify(cpus, cmd, 3, 2)
        verify(cpus, cmd, 1, 6)
        print("4094x513 96 steps 4x2: 12 distinct layers, 8 solves, clocks, CPUs and both layers matched")
        for first, count in ((0, 1), (1, 0), (6, 2)):
            reject(cpus, cmd, first, count, "nonempty subrange")
        # Leave step 96 intact. Only a real check of step 95 can detect these failures.
        with (refs/f"{NX}x{NY}-3.bin").open("r+b") as ref:
            ref.seek(LAYER + (NX+3)*8)
            ref.write(struct.pack("=d", -123.0))
        reject(cpus, cmd, 3, 1, "two-layer mismatch")
        with (refs/f"{NX}x{NY}-4.bin").open("r+b") as ref:
            ref.truncate(2*LAYER-1)
        reject(cpus, cmd, 4, 1, "missing or short serial reference")
        print("Rejected three invalid ranges and corrupt or truncated second layers")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    check(parser.parse_args().build)
