"""Replay results without Git history, MPI or access to the measurement host."""
import contextlib
import csv
import io
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import cadence_report as report
from cadence_run import order

DATA = Path(__file__).resolve().parents[1]/"evidence/hybrid-cadence"


class Cadence(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            path = Path(tmp)
            report.report(DATA,path)
            for name in ("batches","summary","relative","paired"):
                file = path/(name+".csv")
                self.assertEqual(file.read_bytes(),(DATA/file.name).read_bytes(),name)

    def test_balance(self):
        for layout in report.LAYOUTS:
            jobs = list(order("confirm",layout))
            self.assertEqual(len(jobs),32)
            for pos in range(4):
                placed = [m for _,m in jobs[pos::4]]
                for mode in report.STAGES["confirm"]:
                    self.assertEqual(placed.count(mode),2)
            for first in range(0,32,4):
                self.assertEqual({k[0] for k,_ in jobs[first:first+4]},{str(first//4+1)})

    def test_effects(self):
        # Omitting the slower batch reverses the direction of the effect.
        base = [[100]*8,[100]*8]
        alt = [[80]*8,[130]*8]
        med,wins,low,high,tail,_,_,_ = report.effects(base,alt)
        self.assertEqual(wins,1)
        for a,b in zip((med,low,high,tail),(5,-20,30,30),strict=True):
            self.assertAlmostEqual(a,b)

    def test_reject(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for stage,file,offset,run in (
                ("confirm","timings.csv",1,lambda: report.collect(root,"confirm","spread")),
                ("paired","1A.csv",0,lambda: report.paired_rows(root,"spread")),
            ):
                path = root/stage/"spread"
                shutil.copytree(DATA/stage/"spread",path)
                raw = path/"raw"/file
                with raw.open(newline="") as f:
                    original = list(csv.reader(f))
                for key,value in ((0,"wrong"),(-3,"nan"),(-3,"0"),(-2,"2e-12"),(-1,"nan")):
                    with self.subTest(stage=stage,key=key,value=value):
                        rows = [r.copy() for r in original]
                        rows[offset][key] = value
                        with raw.open("w",newline="") as f:
                            csv.writer(f).writerows(rows)
                        with self.assertRaises(ValueError):
                            run()
                for rows in (original[:-1],original+[original[-1]]):
                    with raw.open("w",newline="") as f:
                        csv.writer(f).writerows(rows)
                    with self.assertRaises(ValueError):
                        run()


if __name__=="__main__":
    unittest.main()
