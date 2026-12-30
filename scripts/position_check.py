"""Exercise all eight static placements against independent numerical references."""
import argparse
import csv
from pathlib import Path

from hybrid import launch
from position_run import CODES, mapping
from stability_run import placement


def check(build):
    base = placement("front")
    table = (Path(__file__).resolve().parents[1]/"evidence/convergence.csv").read_text()
    for code in CODES:
        cpus = mapping(base,code)
        field = launch(cpus,4,2,[build/"wave_fields","2","position"])
        lines = [v for v in field.splitlines() if v.startswith("sine N=2048")]
        if len(lines)!=2:
            raise ValueError("missing eigenmode check")
        for line,step in zip(lines,(96,95),strict=True):
            if not line.startswith(f"sine N=2048 step={step} ") or not 0<=float(line.split("=")[-1])<=1e-12:
                raise ValueError("incorrect layer or sine amplitude")
        result = launch(cpus,4,2,[build/"heat2d_hybrid","--threads","2","--schedule",
                                    "adaptive-block8","--adjust-at","8,24","verify"])
        if result!=table:
            raise ValueError(f"{code} convergence differs from serial")
        print(code,*cpus,"convergence=matched",*lines,flush=True)

    seq = CODES+"IJ"
    rows = launch(base,4,2,[build/"hybrid_rounds","4094","513","96","2","check",
                            str(len(seq)),"time","adaptive-block8","8,24","--placements",seq])
    records = csv.reader(rows.splitlines())
    for i,code in enumerate(seq,1):
        if next(records,[])!=["place",str(i),code,*map(str,mapping(base,code))]:
            raise ValueError("wrong thread assignment")
        row = next(records,[])
        if (len(row)!=5 or row[:2]!=["solve",str(i)] or
                not float(row[2])>0 or not float(row[3])==float(row[4])==0):
            raise ValueError("missing solve or incorrect fields")
    if next(records,None) is not None:
        raise ValueError("extra record")
    print("4094x513 96 steps A-J masks and both layers matched")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    check(p.parse_args().build)
