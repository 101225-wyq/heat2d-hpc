"""Check initialization on the full domain and across uneven partition edges."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from batch_run import measure
from init_run import MODES
from stability_run import placement


def check(build, nx, ny):
    cpus = placement("front")
    with TemporaryDirectory(dir=build) as temp:
        cmd = [build/"hybrid_batch", str(nx), str(ny), Path(temp)/"refs"]
        subprocess.run([*cmd,"reference"], check=True)
        for mode in MODES:
            rows,_ = measure(cpus,cmd,6,mode)
            if (len(rows)!=15 or rows[1]!=["mode",mode] or
                    rows[2][:6]!=["job",str(nx),str(ny),"96","1","6"] or
                    list(map(int,rows[2][10:]))!=cpus):
                raise ValueError("wrong job or affinity")
            previous = int(rows[2][8])
            for i in range(6):
                prep,case = rows[3+2*i:5+2*i]
                if (prep[:2]!=["prepare",str(i+1)] or case[:2]!=["case",str(i+1)] or
                        not float(case[6])==float(case[7])==0):
                    raise ValueError("missing case or inaccurate fields")
                a,g,s = map(int,prep[2:])
                r,u,v,c = map(int,case[2:6])
                if not (previous<a<g<=s<r<u<v<c and (s>g)==(mode=="scatter")):
                    raise ValueError("incorrect initialization stamps")
                previous = c
            print(f"{nx}x{ny} {mode}: 6 solves, exact two-layer matches, CPUs and clocks checked",flush=True)
        bad = subprocess.run([*cmd,"1","6","invalid"],capture_output=True,text=True)
        if not bad.returncode or "expected scatter" not in bad.stderr:
            raise ValueError("unknown initializer did not fail")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("--full-size",action="store_true")
    args=p.parse_args()
    check(args.build,4094,513)
    if args.full_size:
        check(args.build,2048,2048)
