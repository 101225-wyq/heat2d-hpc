"""Recompute the archived initialization comparison and test malformed traces."""
import csv
import io
from contextlib import redirect_stdout
from itertools import permutations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import init_report as report
import init_confirm as confirm
from init_run import MODES, schedule

DATA = ROOT/"evidence/hybrid-init"


class InitialRecords(unittest.TestCase):
    def test_orders(self):
        plan = list(schedule())
        self.assertEqual(len(plan),72)
        for i,(block,slot,_) in enumerate(plan):
            self.assertEqual((block,slot),(i//3+1,i%3+1))
        for i in range(0,72,18):
            self.assertCountEqual([tuple(t[2] for t in plan[j:j+3])
                                   for j in range(i,i+18,3)],permutations(MODES))
        first = [m for _,slot,m in confirm.schedule() if slot==1]
        self.assertEqual(first.count("original"),8)
        self.assertEqual(first.count("factor"),8)

    def test_accounting(self):
        groups,cases = report.read(DATA)
        self.assertEqual((len(groups),len(cases)),(72,432))
        for g in groups:
            self.assertAlmostEqual(g["total_ms"],sum(g[k] for k in
                ("lifetime_ms","prepare_ms","solve_ms","gather_ms","check_ms")))
            self.assertAlmostEqual(g["prepare_ms"],sum(g[k] for k in report.PARTS))
            self.assertEqual(g["scatter_ms"]>0,g["mode"]=="scatter")
            queue = [r for r in cases if r[:3]==[g[k] for k in report.KEY]]
            self.assertEqual([r[3] for r in queue],list(range(1,7)))
            self.assertAlmostEqual(g["prepare_ms"],sum(sum(r[4:8]) for r in queue))

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            report.report(DATA,out)
            for name in report.HEADER:
                path = out/(name+".csv")
                self.assertEqual(path.read_bytes(),(DATA/path.name).read_bytes())
            with redirect_stdout(io.StringIO()):
                confirm.report(DATA/"confirm",out)
            self.assertEqual((out/"pairs.csv").read_bytes(),(DATA/"confirm/pairs.csv").read_bytes())

    def test_reject(self):
        with (DATA/"raw.csv").open() as stream:
            rows = csv.reader(stream)
            for key in list(schedule())[:3]:
                chunk = [next(rows) for _ in range(16)]
                cpus = list(map(int,chunk[3][10:]))
                g = chunk[4][3]
                invalid = g if key[2]=="scatter" else str(int(g)+1)
                for row,col,bad in [
                        (0,5,"nan"),(0,8,"1"),(1,2,chunk[3][9]),(2,1,"wrong"),
                        (3,10,chunk[3][11]),(4,1,"2"),(4,2,g),(4,4,invalid),
                        (5,2,chunk[4][4]),(5,6,"nan"),(15,7,"1e-15")]:
                    with self.subTest(mode=key[2],row=row,col=col):
                        changed = [r.copy() for r in chunk]
                        changed[row][col] = bad
                        with self.assertRaises(ValueError):
                            report.unpack(iter(changed),key,cpus)
                with self.assertRaises(ValueError):
                    report.unpack(iter(chunk[:-1]),key,cpus)


if __name__=="__main__":
    unittest.main()
