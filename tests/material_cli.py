"""End-to-end checks of CSV validation, projection and restart."""
import csv
from math import inf, nextafter
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
EXE = Path(sys.argv[1]).resolve()
SOURCE = ROOT/"examples"/"two_layer.csv"
WALLS = ["D:100", "D:20", "N:0", "N:0"]


def run(*args, reject=False):
    result = subprocess.run([EXE, *map(str, args)], capture_output=True, text=True, timeout=15)
    if reject:
        if result.returncode != 1 or result.stdout or not result.stderr:
            raise RuntimeError(f"invalid input was not cleanly rejected: {args}")
    elif result.returncode != 0 or result.stderr or not result.stdout:
        raise RuntimeError(f"CLI failure: {args} {result.stderr}")
    return result.stdout


def test(path):
    limit = float(run("limit", SOURCE, *WALLS))
    projected = list(csv.DictReader(run("solve", SOURCE, 0, limit, *WALLS).splitlines()))
    if len(projected) != 18 or any(float(r["u"]) != (100 if r["i"] == "0" else 20) for r in projected):
        raise ValueError("wrong fixed boundary projection")
    path.write_text(run("solve", SOURCE, 17, limit, *WALLS))
    if run("solve", path, 23, limit, *WALLS) != run("solve", SOURCE, 40, limit, *WALLS):
        raise ValueError("CSV restart changed the temperature field")
    run("solve", path, 1, nextafter(limit, inf), *WALLS, reject=True)
    run("limit", path, "D:2", "D:3", "D:1", "N:0", reject=True)
    run("limit", path, "N:0", "N:0", "N:0", "R:-1:10", reject=True)
    run("solve", SOURCE, 1, "nan", *WALLS, reject=True)
    with SOURCE.open(newline="") as f:
        rows = list(csv.reader(f))
    invalid = [rows[1:], rows[:-1], rows[:5]+rows[6:], rows+[rows[-1]], rows+[[]]]
    for i, key, value in ((1, "i", "-1"), (2, "y", ".2"), (7, "x", "4"),
                          (3, "capacity", "0"), (4, "k", "-1"), (5, "source", "inf"),
                          (7, "u", "nan"), (10, "k", ""), (11, "j", "1.2")):
        bad = rows[i].copy()
        bad[rows[0].index(key)] = value
        invalid.append([*rows[:i], bad, *rows[i+1:]])
    for data in invalid:
        with path.open("w", newline="") as f:
            csv.writer(f).writerows(data)
        run("limit", path, *WALLS, reject=True)
    print(f"projection, 17+23 step restart and {len(invalid)+4} rejection cases passed")


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        test(Path(tmp)/"points.csv")
