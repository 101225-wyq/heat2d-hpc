"""H81: balanced sparse observations. H82: three uninstrumented row kernels."""
import argparse
from contextlib import ExitStack
import csv
import gzip
from math import isfinite
from pathlib import Path

from mixed_cpu_run import CPUS, FILES, KEY, encode
from mixed_hybrid_run import idle_window, launch, prepare
from mixed_wave_run import JOBS, PLAIN

MODES = ("direct", "direct-wide", "direct-tuned")
OBSERVED = MODES[::2]
LEVELS = ("off", "thin", "watch")
ANCHOR = KEY+"start utc synced end".split()
FIELDS = "hvs hyp cal res other timer soft".split()
IRQ = KEY+["begin", "middle", "end"]+[f"{s}{cpu}" for cpu in CPUS for s in FIELDS]
LOGS = {**FILES, "anchors.csv": ANCHOR, "irq.csv.gz": IRQ}
COUNTS = {"first": 60, "repeat": 60, "profile": 48, "replica": 48, "control": 4}


def design(phase):
    for j in range(COUNTS[phase]):
        if phase in ("first", "repeat"):
            # Each job visits four permutations. Across six jobs each mode
            # occupies every position equally often and both orders occur.
            seq = []
            for i in range(4):
                k = (j+5*i+(phase=="repeat")) % 6
                seq.extend((MODES if k<3 else MODES[::-1])[(k+t)%3] for t in range(3))
            yield j+1, 0, seq
        elif phase=="control":
            yield j+1, 15, [(m, "pulse") for m in OBSERVED[::(-1 if j%2 else 1)]]
        else:
            choices = [(m, l) for l in LEVELS for m in OBSERVED]
            base = j if phase=="profile" else 5*j+1
            offset = (j if phase=="profile" else 15-j) % 16
            # Four balanced six-case blocks. All offsets represented 3x.
            seq = [choices[(base+block+i)%6] for block in (0, 3, 1, 4)
                   for i in (0, 1, 5, 2, 4, 3)]
            yield j+1, offset, seq


def split(lines, files, job, cases):
    clean = []
    slot = 0
    for line in lines:
        if line[0] in ("anchor", "irq"):
            name = "anchors.csv" if line[0]=="anchor" else "irq.csv.gz"
            row = [job, slot+1, *cases[slot], *line[1:]]
            if len(row)!=len(LOGS[name]):
                raise ValueError("incorrect observation width")
            files[name].writerow(row)
        else:
            slot += line[0]=="case"
            clean.append(line)
    encode(clean, files, job, cases)


def run(build, output, phase, checkpoint=None):
    plain = phase in ("first", "repeat")
    binary = prepare(build, output, list(CPUS))
    if not plain:
        binary = binary.with_name("mixed_cpu_bench")
    env = output/"environment.txt"
    env.write_text(env.read_text().replace(", 96 independent diagnostic steps", "")
                   + f"4x2 DRNR 256, K16, {binary.name} {phase}, separate diagnostic jobs\n")
    with ExitStack() as stack:
        files = {}
        logs = {"jobs.csv": JOBS, "records.csv": PLAIN} if plain else LOGS
        for name, header in logs.items():
            f = (gzip.open(output/name, "wt", compresslevel=3, newline="")
                 if name.endswith(".gz") else (output/name).open("w", newline=""))
            files[name] = csv.writer(stack.enter_context(f), lineterminator="\n")
            files[name].writerow(header)
        for job, offset, cases in design(phase):
            if checkpoint:
                checkpoint(f"{phase}-{job}")
            gate = idle_window(CPUS)
            args = ([(256, f"DRNR:{m}:16:plain") for m in cases] if plain
                    else [(256, f"{m}:{l}") for m, l in cases])
            lines, elapsed = launch(binary, CPUS, 4, offset, args)
            if plain:
                for slot, (m, row) in enumerate(zip(cases, lines, strict=True), 1):
                    if (len(row)!=6 or row[:2]!=["plain", args[slot-1][1]]
                            or not all(isfinite(float(x)) for x in row[2:])
                            or not all(0<=float(x)<=1e-12 for x in row[4:])):
                        raise ValueError("invalid untraced solve")
                    files["records.csv"].writerow([job, slot, m, *row[2:]])
            else:
                split(lines, files, job, cases)
            files["jobs.csv"].writerow([job, offset, *gate, elapsed])
            print(f"{phase} job {job} {elapsed:.2f}s", flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("phases", nargs="+", choices=COUNTS)
    args = parser.parse_args()
    for phase in args.phases:
        run(args.build, args.root/phase, phase)
