"""Replay the six-solve policy comparison without access to the timing host."""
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
import recovery_report as report
from recovery_run import jobs

DATA = ROOT/"evidence/hybrid-recovery"


class RecoveryRecords(unittest.TestCase):
    def test_trigger_boundaries(self):
        samples = [100,110,100,120,130,140]
        self.assertEqual(report.trigger("F",samples,100),0)
        self.assertEqual(report.trigger("B",samples,100),2)
        self.assertEqual(report.trigger("b",samples,100),0)
        self.assertEqual(report.trigger("e",[110,70,120,130,80,50],100),4)
        self.assertEqual(report.trigger("E",[90,90,90,90,105,120],100),0)

    def test_four_arm_balance(self):
        for stage, choice, arms in (("screen", None, "MSBE"),
                                    ("confirm", "B", "FMBb"),
                                    ("confirm", "E", "FMEe")):
            with self.subTest(stage=stage, choice=choice):
                orders = [order for _, order in jobs(stage, choice)]
                self.assertEqual(len(orders), 16)
                for order in orders:
                    self.assertEqual(order[4:], order[:4][::-1])
                    self.assertCountEqual(order[:4], arms)
                for first in range(0, 16, 4):
                    cohort = orders[first:first+4]
                    for col in zip(*cohort, strict=True):
                        self.assertCountEqual(col, arms)
                    # Each half separately balances predecessors. The middle
                    # boundary intentionally repeats the fourth policy.
                    for start in (0, 4):
                        edges = Counter(pair for order in cohort
                                        for pair in pairwise(order[start:start+4]))
                        self.assertEqual(edges, Counter(permutations(arms, 2)))

    def test_pair_balance(self):
        for choice in "BEbe":
            with self.subTest(choice=choice):
                orders = [order for _, order in jobs("repeat", choice)]
                self.assertEqual(len(orders), 12)
                for order in orders:
                    pairs = [order[i:i+2] for i in range(0, len(order), 2)]
                    self.assertCountEqual(pairs, ["F"+choice, choice+"F"]*2)
                for col in zip(*orders, strict=True):
                    self.assertCountEqual(col, ("F"+choice)*6)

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
            file = source/"screen/raw/1.csv"
            original = file.read_bytes()
            out = Path(tmp)/"replay"
            out.mkdir()
            for change in ("threshold", "hit", "active", "restore", "rank_total",
                           "nonfinite", "previous_error", "duplicate"):
                with self.subTest(change=change):
                    rows = list(csv.reader(io.StringIO(original.decode())))
                    group = next(r for r in rows if r[0] == "group")
                    places = next(r for r in rows if r[0] == "map")
                    rank = next(r for r in rows if r[0] == "rank")
                    if change == "threshold":
                        group[3] = str(int(group[3])+1)
                    elif change == "hit":
                        group[4] = "1" if group[4] == "0" else "0"
                    elif change in ("active", "restore"):
                        i = 10 if change == "active" else 18
                        places[i], places[i+1] = places[i+1], places[i]
                    elif change == "rank_total":
                        rank[3] = "1e-9"
                    elif change == "nonfinite":
                        rank[-1] = "nan"
                    elif change == "previous_error":
                        next(r for r in rows if r[0] == "check")[-1] = "2e-12"
                    else:
                        rows.append(rows[-1].copy())
                    with file.open("w", newline="") as f:
                        csv.writer(f).writerows(rows)
                    try:
                        with self.assertRaises(ValueError):
                            report.report(source, out)
                    finally:
                        file.write_bytes(original)


if __name__ == "__main__":
    unittest.main()
