"""Replay both campaigns and reject broken phase, timing and probe records."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import wave_report as report
from balance_report import save
from selection_run import TRACE
from wave_run import METRICS

DATA = Path(__file__).resolve().parents[1]/"evidence/hybrid-stability"


class WaveRecords(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            for confirm in (False,True):
                result, loads = report.summarize(DATA,confirm)
                self.assertEqual(len(loads),16 if confirm else 32)
                self.assertEqual(len(result["summary"]),16)
                self.assertEqual(len(result["effects"]),20)
                self.assertEqual(len(result["batch"]),16 if confirm else 24)
                for row in result["summary"]:
                    self.assertEqual(row[6],32 if confirm else 48)
                    if row[5] in ("damped","blend"):
                        self.assertEqual(row[11:13], (0,0))
                for key,values in result.items():
                    name = ("confirm-" if confirm else "")+key+".csv"
                    path = Path(tmp)/name
                    save(path,report.HEADERS[key],values)
                    self.assertEqual(path.read_bytes(), (DATA/name).read_bytes())

    def test_decisions(self):
        for phase in ("time","diagnose"):
            folder = DATA/"paired"/(phase+"1A")
            def rows(file):
                with (folder/file).open() as f:
                    return list(csv.reader(f))[1:5]
            trial = (phase,"A",2048,2048,96,4,2,1,1,"damped")
            wall = float(rows("timings.csv")[0][-3])
            def replay(t,m):
                return report.verify(iter(t),trial,wall,iter(m))
            tr, met = rows("decisions.csv"), rows("metrics.csv")
            self.assertEqual(replay(tr,met)[1:3],(0,0))
            with self.assertRaises(ValueError):
                replay(tr,met[:-1])
            for field,bad in [("prefix",12),("choice",4),("shift",32),("reductions",1),
                              ("rank",2),("mpi","nan")]:
                copy = rows("decisions.csv")
                copy[0][TRACE.index(field)] = str(bad)
                with self.assertRaises(ValueError):
                    replay(copy,met)
            for field,bad in [("rank",1),("elapsed",wall+1),("cpu","nan"),("major",1.5),
                              ("involuntary",-1),("rows",7),("primary",wall+1)]:
                copy = rows("metrics.csv")
                copy[0][METRICS.index(field)] = str(bad)
                with self.assertRaises(ValueError):
                    replay(tr,copy)

    def test_statistics(self):
        self.assertEqual(report.ranks([20,30,10,20]), [1.5,3,0,1.5])
        self.assertEqual(report.rho([1,2,3],[9,8,7]), -1)
        self.assertEqual(report.rho([1,2,3],[1,1,1]), "")
        self.assertEqual(report.savings([2,4,6],[1,2,6]),.5)
        self.assertAlmostEqual(report.p90([1,2,3,4]),3.7)


if __name__ == "__main__":
    unittest.main()
