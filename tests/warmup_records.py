"""Replay fixed-placement warmup groups and check their timing boundaries."""
import csv
from itertools import product
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import warmup_report as report
from warmup_run import blocks, jobs, schedule

DATA = ROOT/"evidence/hybrid-warmup"


class WarmupRecords(unittest.TestCase):
    def test_balance(self):
        plan = list(blocks())
        self.assertEqual(len(plan),20)
        for i in range(0,20,4):
            self.assertCountEqual(plan[i:i+4],product(("fresh","shared"),("DWWD","WDDW")))
        expected = []
        for block,(first,order) in enumerate(plan,1):
            groups = ["WT" if m=="W" else "D" for m in order]
            for scope in (first,"fresh" if first=="shared" else "shared"):
                orders = groups if scope=="fresh" else ["P"+"".join(groups)]
                for slot,roles in enumerate(orders,1):
                    expected.append((str(len(expected)+1),roles,block,scope,slot))
        self.assertEqual(list(schedule()),expected)
        self.assertEqual(list(jobs()),[r[:2] for r in expected])

    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            report.report(DATA,out)
            for name in report.HEADER:
                path = out/(name+".csv")
                self.assertEqual(path.read_bytes(),(DATA/path.name).read_bytes(),name)

    def test_targets(self):
        rows = report.targets(DATA)
        self.assertEqual(len(rows),160)
        for scope in ("fresh","shared"):
            subset = [x for x in rows if x["scope"]==scope]
            for i,row in enumerate(subset):
                self.assertEqual(row["position"],i%4+1)
                # P and W are not previous measured targets.
                prior = "" if scope=="fresh" or i%4==0 else subset[i-1]["solve6_ms"]
                self.assertEqual(row["prior_last_ms"],prior)
                if row["mode"]=="D":
                    self.assertEqual(row["warm_ms"],0)
                    self.assertEqual(row["target_ms"],row["compute_ms"])
                    self.assertEqual(row["target_ms"],row["span_ms"])
                else:
                    self.assertGreater(row["span_ms"],row["compute_ms"])
                    self.assertGreater(row["compute_ms"],row["target_ms"])

    def test_reject(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = shutil.copytree(DATA,Path(tmp)/"source")
            out = Path(tmp)/"replay"
            out.mkdir()

            def reject(path,bad):
                original = path.read_bytes()
                try:
                    path.write_text(bad)
                    with self.assertRaises(ValueError):
                        report.report(source,out)
                finally:
                    path.write_bytes(original)

            plan = source/"jobs.json"
            orders = json.loads(plan.read_text())
            next(r for r in orders if r[1]=="WT")[1] = "TW"
            reject(plan,json.dumps(orders))
            raw = source/"raw"
            wt = next(raw/(j+".csv") for j,s in jobs() if s=="WT")
            for change in ("role","short","nan","map","current","previous","missing","overlap"):
                with self.subTest(change=change):
                    path = raw/"load.csv" if change=="overlap" else wt
                    rows = list(csv.reader(path.read_text().splitlines()))
                    if change=="overlap":
                        k = rows[0].index("started")
                        rows[2][k] = rows[1][k]
                    elif change=="role":
                        rows[13][2] = "D"
                    elif change=="short":
                        # Exclude the warmup on just one rank, leaving other spans intact.
                        rows[13][3] = rows[16][3]
                    elif change=="nan":
                        rows[13][-1] = "nan"
                    elif change=="map":
                        rows[2][2],rows[2][3] = rows[2][3],rows[2][2]
                    elif change=="current":
                        rows[12][-2] = "2e-12"
                    elif change=="previous":
                        rows[-1][-1] = "2e-12"
                    else:
                        del rows[:13]
                    reject(path,"\n".join(",".join(r) for r in rows)+"\n")


if __name__=="__main__":
    unittest.main()
