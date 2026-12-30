"""Check the fixed-CPU design and replay archived placements without MPI."""
from collections import Counter
import contextlib
import csv
import io
from itertools import pairwise, permutations
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import position_report as report
from position_run import CODES, jobs, latin, mapping

DATA = ROOT/"evidence/hybrid-position"


class PositionRecords(unittest.TestCase):
    def test_mapping(self):
        cpus = list(range(0, 16, 2))
        for code, expected in {
            "A": [0, 2, 4, 6, 8, 10, 12, 14],
            "B": [4, 6, 8, 10, 12, 14, 0, 2],
            "E": [2, 0, 6, 4, 10, 8, 14, 12],
            "F": [6, 4, 10, 8, 14, 12, 2, 0],
            "I": [2, 0, 4, 6, 10, 8, 12, 14],
            "J": [0, 2, 6, 4, 8, 10, 14, 12],
        }.items():
            self.assertEqual(mapping(cpus, code), expected, code)
        for code in CODES+"IJ":
            self.assertCountEqual(mapping(cpus, code), cpus)
        for invalid in (cpus[:-1], cpus[:-1]+[0]):
            with self.assertRaises(ValueError):
                mapping(invalid, "A")
        with self.assertRaises(ValueError):
            mapping(cpus, "X")

    def test_balance(self):
        # Each rank/role slot visits all eight CPUs across the full rotations.
        cpus = [21, 4, 12, 16, 0, 3, 11, 19]
        for slot in zip(*(mapping(cpus, c) for c in CODES), strict=True):
            self.assertCountEqual(slot, cpus)
        for _, _, code, sequence in jobs("static"):
            self.assertEqual(set(sequence), {code})
            self.assertCountEqual(mapping(cpus, code), cpus)

        # Williams balance holds inside each eight-solve cohort.
        orders = [latin(i) for i in range(8)]
        for stage in ("cross", "screen"):
            sequences = [seq for _, _, _, seq in jobs(stage)]
            self.assertEqual(len(sequences), 8)
            for start in (0, 8, 16):
                cohort = [s[start:start+8] for s in sequences]
                self.assertCountEqual(cohort, orders)
                for column in zip(*cohort, strict=True):
                    self.assertCountEqual(column, CODES)
                self.assertEqual(Counter(pair for s in cohort for pair in pairwise(s)),
                                 Counter(permutations(CODES, 2)))

    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            out = Path(tmp)
            report.report(DATA, out)
            for name in report.HEADER:
                file = out/(name+".csv")
                self.assertEqual(file.read_bytes(), (DATA/file.name).read_bytes(), name)

    def test_reject(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            source = shutil.copytree(DATA, Path(tmp)/"source")
            out = Path(tmp)/"replay"
            out.mkdir()
            for stage, job, change in (
                ("static", "load", "order"),
                ("static", "1A", "thread_cpu"),
                ("static", "1A", "roles"),
                ("static", "1A", "previous_error"),
                ("static", "1A", "extra"),
                ("cross", "1A", "place_cpu"),
                ("cross", "1A", "place_code"),
            ):
                with self.subTest(change=change):
                    file = source/stage/"raw"/(job+".csv")
                    original = file.read_bytes()
                    with file.open(newline="") as f:
                        rows = list(csv.reader(f))
                    if change == "order":
                        rows[1], rows[2] = rows[2], rows[1]
                    elif change == "extra":
                        rows.append(rows[-1].copy())
                    elif change == "previous_error":
                        next(r for r in rows if r[0] == "solve")[-1] = "2e-12"
                    elif change in ("roles", "thread_cpu"):
                        a, b = [r for r in rows if r[0] == "thread"][:2]
                        column = 3 if change == "roles" else 5
                        a[column], b[column] = b[column], a[column]
                    else:
                        row = next(r for r in rows if r[0] == "place")
                        if change == "place_cpu":
                            row[3], row[4] = row[4], row[3]
                        else:
                            row[2] = "E" if row[2] != "E" else "A"
                    with file.open("w", newline="") as f:
                        csv.writer(f).writerows(rows)
                    try:
                        with self.assertRaises(ValueError):
                            report.report(source, out)
                    finally:
                        file.write_bytes(original)


if __name__ == "__main__":
    unittest.main()
