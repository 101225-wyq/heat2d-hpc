"""Rebuild measured tables without requiring live MPI or access to PMU events."""
import contextlib
import csv
import io
from itertools import product
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import round_report as report
import tail_snapshot as snapshot

DATA = Path(__file__).resolve().parents[1]/"evidence/hybrid-rounds"


class RoundRecords(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            path = Path(tmp)
            report.report(DATA,path)
            self.assertEqual(len(list(path.glob("*.csv"))),6)
            for f in path.glob("*.csv"):
                self.assertEqual(f.read_bytes(),(DATA/f.name).read_bytes(), f.name)
            with (path/"rounds.csv").open(newline="") as f:
                survey = sorted((r for r in csv.DictReader(f) if r["stage"]=="survey"),
                                key=lambda r: float(r["ms"]))
            self.assertEqual(len(survey), 72)
            self.assertEqual(sum(float(r["slow_worker_involuntary"])==0 for r in survey[-18:]), 15)
            for r in survey:
                self.assertAlmostEqual(float(r["slow_worker_ns_row"])*float(r["slow_worker_rows"])*1e-6,
                                       float(r["worker_max_ms"]), places=6)
        for kind, layout in product(("ab", "gate"), ("spread", "front", "back")):
            path = DATA/(kind+"-"+layout)
            with contextlib.redirect_stdout(io.StringIO()) as out:
                snapshot.report(path)
            self.assertEqual(out.getvalue(),(path/"summary.csv").read_text())

    def test_reject(self):
        changes = [
            ("mpi",report.MPI,"calls","191"), ("mpi",report.MPI,"late","1"),
            ("thread",report.THREAD,"running","0"), ("thread",report.THREAD,"cpu","99"),
            ("thread",report.THREAD,"elapsed","1"), ("thread",report.THREAD,"rows","0"),
            ("thread",report.THREAD,"involuntary","0.25"),
            ("solve",report.SOLVE,"current_diff","nan"), ("solve",report.SOLVE,"previous_diff","1"),
            ("split",report.SPLIT,"before","129"), ("split",report.SPLIT,"after","-100"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            shutil.copytree(DATA/"confirm",path/"confirm")
            raw=path/"confirm/raw/d1D.csv"
            with raw.open(newline="") as f:
                original=list(csv.reader(f))
            for kind,header,key,value in changes:
                with self.subTest(key=key):
                    rows=[r.copy() for r in original]
                    row=next(r for r in rows if r[0]==kind)
                    row[1+header.index(key)]=value
                    with raw.open("w",newline="") as f:
                        csv.writer(f).writerows(rows)
                    with self.assertRaises(ValueError):
                        list(report.stage_rows(path,"confirm"))


if __name__=="__main__":
    unittest.main()
