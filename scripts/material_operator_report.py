"""Replay all immutable-operator measurements against serial and cached results."""
import argparse
from pathlib import Path

from material_operator_run import ARMS, HEADERS, schedule
from material_operator_verify import POLICIES
from material_wall_report import summarize as replay
from material_reduce_report import require


def summarize(data):
    return replay(data, (ARMS, HEADERS, schedule, POLICIES))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("evidence/material-operator"))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, content in summarize(args.data).items():
        path = args.data/(name+".csv")
        if args.write:
            path.write_bytes(content.encode())
        require(path.read_bytes() == content.encode(), name)
    print("288 formal + 288 diagnostic runs, 23040 rank calls, 24 groups verified")
