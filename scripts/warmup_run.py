"""Matched 2 x 2 comparison of MPI process reuse and one extra warmup group."""
import argparse
from itertools import product
from pathlib import Path
from random import Random

from recovery_run import capture_plan

SCOPES = ("fresh","shared")
ORDERS = ("DWWD","WDDW")


def blocks():
    rng = Random(5152)
    variants = list(product(SCOPES,ORDERS))
    for _ in range(5):
        yield from rng.sample(variants,len(variants))


def schedule():
    job = 0
    for block,(first,order) in enumerate(blocks(),1):
        for scope in (first,"shared" if first=="fresh" else "fresh"):
            # P is the initial predecessor in a shared job. D goes straight
            # to work, while WT adds a full six-solve warmup before T.
            groups = [m.replace("W","WT") for m in order]
            plans = groups if scope=="fresh" else ["P"+"".join(groups)]
            for slot,plan in enumerate(plans,1):
                job += 1
                yield str(job),plan,block,scope,slot


def jobs():
    return [(job,plan) for job,plan,*_ in schedule()]


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--power",required=True)
    args = parser.parse_args()
    capture_plan(args.build,args.directory,jobs(),args.power,explicit_groups=True)
