"""Compare fresh MPI jobs with one shared job in each matched block."""
import argparse
from itertools import product
from pathlib import Path
from random import Random

from recovery_run import LIMIT, capture_plan

SCOPES = ("fresh","shared")


def blocks():
    """Cross four pair orientations, balancing first scope and boundary transitions."""
    rng = Random(4950)
    bits = list(product(range(2),repeat=2))
    for a,b in rng.sample(bits,4):
        for x,y in rng.sample(bits,4):
            # In each quartet every adjacent pair of bits takes all four
            # combinations. Across quartets all 16 sequences occur once.
            order = "".join(("Fe","eF")[i] for i in (x,y,x^a,y^b))
            yield SCOPES[x^y^b],order


def schedule():
    job = 0
    for block,(first,order) in enumerate(blocks(),1):
        for scope in (first,SCOPES[1-SCOPES.index(first)]):
            for start,modes in (enumerate(order,1) if scope=="fresh" else [(1,order)]):
                job += 1
                yield str(job),modes,block,scope,start


def jobs():
    return [(j,modes) for j,modes,*_ in schedule()]


def probe_jobs():
    # The second group of every pair is a fixed probe. Alternate FF/eF
    # in mirrored order and force every e to switch after solve two.
    for j,first in enumerate("FeeFeFFeFeeF",1):
        prefix = "FeeF" if first=="F" else "eFFe"
        yield str(j),"".join(m+"F" for m in prefix)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("--power",required=True)
    p.add_argument("--probe",action="store_true",help="force the preceding intervention, measure F")
    a = p.parse_args()
    plan = list(probe_jobs()) if a.probe else jobs()
    capture_plan(a.build,a.directory,plan,a.power,0 if a.probe else LIMIT)
