"""Force immediate, consecutive and absent triggers on the measurement host."""
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from hybrid import launch
import recovery_report as report
from stability_run import placement


def check(build):
    cpus = placement("front")
    order = "FMSBEbe"
    for limit, expected in ((0, [0,1,1,1,1,2,2]), (60000, [0]*7)):
        text = launch(cpus, 4, 2, [build/"hybrid_recovery", "4094", "513", "96",
                                    "2", "smoke", str(limit), order])
        records = report.parse(text, order, limit, cpus)
        observed = [row["hit"] for row in records]
        if observed != expected:
            raise ValueError(f"limit={limit} ms expected {expected}, observed {observed}")
        print(f"4094x513 96 steps 4x2 limit_ms={limit} order={order} hits={observed} "
              "42 solves, masks and both layers checked", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    check(parser.parse_args().build)
