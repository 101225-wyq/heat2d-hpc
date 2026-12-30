"""Check queue accounting, order balance, exact replay and corrupted records."""
import csv
from itertools import permutations
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))

import batch_report as report
from batch_run import schedule

DATA = ROOT/"evidence/hybrid-batch"


class BatchRecords(unittest.TestCase):
    def test_schedule(self):
        plan = list(schedule())
        self.assertEqual(len(plan), 72)
        for i in range(0, 72, 18):
            orders = [tuple(x[2] for x in plan[j:j+3]) for j in range(i, i+18, 3)]
            self.assertCountEqual(orders, permutations([1,2,6]))
        for i, (block, slot, _) in enumerate(plan):
            self.assertEqual((block,slot), (i//3+1, i%3+1))

    def test_boundaries(self):
        # Outer intervals include process creation and launcher exit. The two
        # Gatherv and validation intervals start on different sides of each cut.
        records = [["launch",100,300],
                   ["job",2048,2048,96,3,2,110,130,133,290,*range(8)],
                   ["case",3,140,180,185,210,0,0],
                   ["case",4,220,257,263,277,0,0]]
        a,b,phases,cases = report.read_job(iter(records), list(range(8)), (1,1,2), 3)
        self.assertEqual((a,b), (100,300))
        self.assertEqual(phases, [10,20,3,17,77,11,39,13,10])
        self.assertEqual([r[3:5] for r in cases], [[3,1],[4,0]])
        self.assertEqual(cases[0][5:], [7e-6,40e-6,5e-6,25e-6])

    def test_pairs_and_phases(self):
        groups,jobs,cases = report.read(DATA)
        self.assertEqual((len(groups),len(jobs),len(cases)), (72,240,432))
        for g in groups:
            key = [g[k] for k in report.KEY]
            js = [r for r in jobs if r[:3]==key]
            cs = [r for r in cases if r[:3]==key]
            self.assertEqual(len(js), 6//g["batch"])
            self.assertEqual([r[3] for r in cs], list(range(1,7)))
            self.assertAlmostEqual(g["total_ms"], sum(r[4] for r in js))
            self.assertAlmostEqual(g["total_ms"], g["lifetime_ms"]+sum(sum(r[5:]) for r in cs))
        summary,pairs,effects = report.compare(groups)
        self.assertEqual([r[2] for r in summary], [144,72,24])
        for row in summary:
            self.assertAlmostEqual(row[6],sum(row[7:]))
            self.assertAlmostEqual(row[3]*row[5],6000)
        self.assertEqual(len(pairs),48)
        self.assertEqual([r[2] for r in effects],[24,12,12]*2)

    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            report.report(DATA,out)
            for name in report.HEADER:
                path = out/(name+".csv")
                self.assertEqual(path.read_bytes(),(DATA/path.name).read_bytes(),name)

    def test_corruption(self):
        with (DATA/"raw.csv").open() as f:
            data = list(csv.reader(f))
        j = next(i for i,r in enumerate(data) if r[0]=="job")
        cpus = list(map(int, data[j][10:]))
        # First queue with more than one launch.
        k = next(i for i,r in enumerate(data) if r[0]=="launch" and data[i-1][0]=="case")
        first = data[j+1]
        for index,field,value in [
                (0,3,"99"), (0,5,"nan"), (0,6,"0.8"), (0,8,"1"),
                (j,2,"1"), (j,10,data[j][11]), (j,9,first[2]),
                (j+1,1,"3"), (j+1,3,first[2]), (j+1,6,"nan"), (j+1,7,"1e-15"),
                (k,1,str(int(data[k][1])+1)), (k,1,str(int(data[k][1])-1))]:
            with self.subTest(index=index, field=field, value=value):
                bad = data.copy()
                bad[index] = data[index].copy()
                bad[index][field] = value
                with self.assertRaises(ValueError):
                    report.parse(iter(bad),cpus)
        for bad in (data[:-1],data+[data[-1]],data[:j]+data[j+1:]):
            with self.assertRaises(ValueError):
                report.parse(iter(bad),cpus)


if __name__ == "__main__":
    unittest.main()
