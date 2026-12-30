"""Exercise warmup timing on an uneven MPI partition and reject malformed plans."""
import argparse
from pathlib import Path
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from hybrid import launch
from warmup_report import parse_groups
from stability_run import placement


def check(build):
    cpus = placement("front")
    order = "PDWTWTD"
    cmd = [build/"hybrid_recovery","4094","513","96","2","smoke","100"]
    data = launch(cpus,4,2,[*cmd,order,"--explicit-groups"])
    rows = parse_groups(data,order,100,cpus)
    for i,row in enumerate(rows):
        if row["role"]=="T":
            lower = max(row["total_ms"],rows[i-1]["total_ms"])
            upper = row["total_ms"]+rows[i-1]["total_ms"]
            if not lower<row["compute_ms"]<=upper+1e-6 or row["span_ms"]<=row["compute_ms"]:
                raise ValueError("missing or double-counted warmup cost")
    print("4094x513, 96 steps, 4x2, PDWTWTD: 42 solves, both layers, masks and timing checked")
    for bad,reason in (("P","missing measured group"),("TW","D or WT"),("DW","D or WT")):
        run = subprocess.run(["mpirun","-n","4",*cmd,bad,"--explicit-groups"],
                             timeout=30,capture_output=True,text=True,stdin=subprocess.DEVNULL)
        if not run.returncode or reason not in run.stderr:
            raise ValueError(f"expected bad explicit group sequence to be rejected: {bad}")
    print("Rejected P, TW and DW plans before solving")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    check(p.parse_args().build)
