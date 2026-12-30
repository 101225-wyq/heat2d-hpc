"""Offline checks for fixed-core timings and the companion diagnostic pass."""
import csv
import itertools
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import mixed_hybrid_report as replay

DATA=ROOT/"evidence"/"mixed-hybrid"


class MixedRecords(unittest.TestCase):
    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out=Path(tmp)
            replay.report(DATA,out)
            for name, count in [("summary.csv",40), ("rotation.csv",8)]:
                with (DATA/name).open() as original, (out/name).open() as result:
                    a,b=list(csv.reader(original)), list(csv.reader(result))
                self.assertEqual(len(a),count+1)
                self.assertEqual(a[0],b[0])
                for expected, actual in zip(a[1:],b[1:],strict=True):
                    for x,y in zip(expected,actual,strict=True):
                        if x!=y:
                            self.assertAlmostEqual(float(x),float(y),places=10)

    def test_order(self):
        pairs=[]
        positions=[]
        for _, order, _, cases in replay.plan():
            pairs.extend(zip(order,order[1:]))
            positions.extend(enumerate(order))
            self.assertEqual(len(set(cases)),10)
        for pair in itertools.permutations(replay.RANKS,2):
            self.assertEqual(pairs.count(pair),3)
        for slot in itertools.product(range(4),replay.RANKS):
            self.assertEqual(positions.count(slot),3)

    def test_reject(self):
        with TemporaryDirectory() as tmp:
            out=Path(tmp)
            for name in ("records","workers","jobs"):
                shutil.copy(DATA/(name+".csv"),out)
            for name,column,bad in [
                    ("records","profile_previous","1e-3"),("records","max_current","nan"),
                    ("records","advance_s","0"),("records","layout","DRNR"),
                    ("jobs","position","2"),("jobs","peak_busy","1"),
                    ("workers","cpu","2"),("workers","exchange_s","0.01"),
                    ("workers","first","1"),("workers","rows","0"),
                    ("workers","compute_s","99"),("workers",None,None)]:
                file=out/(name+".csv")
                with (DATA/file.name).open() as original:
                    rows=list(csv.reader(original))
                if column:
                    rows[1][rows[0].index(column)]=bad
                else:
                    rows.pop()
                with file.open("w",newline="") as handle:
                    csv.writer(handle).writerows(rows)
                with self.subTest(name=name,column=column), self.assertRaises(ValueError):
                    replay.load(out)
                shutil.copy(DATA/file.name,file)


if __name__=="__main__":
    unittest.main()
