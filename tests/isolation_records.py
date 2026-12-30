"""Check launch isolation, balanced predecessors and archived recovery traces."""
import csv
import io
from itertools import product
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import isolation_report as report
from isolation_run import blocks, jobs, probe_jobs

DATA = ROOT/"evidence/hybrid-isolation"


class IsolationRecords(unittest.TestCase):
    def test_balance(self):
        plan = list(blocks())
        self.assertCountEqual((order for _, order in plan),
                              ("".join(p) for p in product(("Fe","eF"), repeat=4)))
        for start in range(0, 16, 4):
            cohort = plan[start:start+4]
            self.assertCountEqual((first for first, _ in cohort), ["fresh","shared"]*2)
            # Only the boundaries between pairs allow all four transitions.
            for i in (1, 3, 5):
                self.assertCountEqual((order[i:i+2] for _, order in cohort),
                                      ["FF","Fe","eF","ee"])

        for i in (1,3,5):
            self.assertCountEqual(((first,order[i:i+2]) for first,order in plan),
                                  list(product(("fresh","shared"),("FF","Fe","eF","ee")))*2)

    def test_forced_probes(self):
        orders = [order for _,order in probe_jobs()]
        self.assertEqual(len(orders),12)
        for order in orders:
            self.assertEqual(order[1::2],"FFFF")
            self.assertIn(order[::2],("FeeF","eFFe"))
        for col in zip(*orders,strict=True):
            self.assertCountEqual(col,"F"*12 if "e" not in col else "Fe"*6)

    def test_jobs(self):
        orders = []
        for first, order in blocks():
            fresh, shared = list(order), [order]
            orders.extend(fresh+shared if first=="fresh" else shared+fresh)
        self.assertEqual(len(orders), 144)
        self.assertEqual(list(jobs()), [(str(i), s) for i, s in enumerate(orders, 1)])

    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            report.report(DATA, out)
            for name in report.HEADER:
                path = out/(name+".csv")
                self.assertEqual(path.read_bytes(), (DATA/path.name).read_bytes(), name)

    def test_distinct_histories(self):
        # Across fresh launches "previous" is absent, but "prior" still
        # follows the external sequence, never a different block or scope.
        _,rows,_ = report.read_plan(DATA,"main",jobs(),100)
        report.annotate(rows)
        for i,r in enumerate(rows):
            first = i%8==0
            prev = "-" if first else rows[i-1]["mode"]
            self.assertEqual(r["prior"],prev)
            self.assertEqual(r["previous"],prev if r["scope"]=="shared" else "-")
            self.assertEqual(r["prior_last_ms"],"" if first else rows[i-1]["solve6_ms"])

    def test_reject(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = shutil.copytree(DATA, Path(tmp)/"source")
            out = Path(tmp)/"replay"
            out.mkdir()

            def reject(path, bad):
                original = path.read_bytes()
                try:
                    if bad is None:
                        path.unlink()
                    else:
                        path.write_text(bad)
                    with self.assertRaises(ValueError):
                        report.report(source, out)
                finally:
                    path.write_bytes(original)

            plan = source/"jobs.json"
            reject(plan, json.dumps(json.loads(plan.read_text())[::-1]))
            raw = source/"raw"
            fresh = next(raw/(job+".csv") for job, s in jobs() if len(s)==1)
            shared = next(raw/(job+".csv") for job, s in jobs() if len(s)==8)
            reject(fresh, None)
            probe = source/"probe"
            env = probe/"environment.txt"
            lines = env.read_text().splitlines()
            lines[7] = "different-build"
            reject(env,"\n".join(lines))
            reject(probe/"raw/1.csv",None)
            timings = (raw/"load.csv").read_text().splitlines()
            # A job must include at least its own measured groups.
            timings[-1] = timings[-1].rsplit(",",1)[0]+",0.0001"
            reject(raw/"load.csv","\n".join(timings))
            for change, path in (("overlap",raw/"load.csv"), ("merged",fresh),
                                 ("hit",fresh), ("restore",shared),
                                 ("current",fresh), ("previous",shared)):
                with self.subTest(change=change):
                    rows = list(csv.reader(path.read_text().splitlines()))
                    if change=="overlap":
                        i = rows[0].index("started")
                        rows[2][i] = rows[1][i]
                    elif change=="merged":
                        rows += rows.copy()
                    elif change=="hit":
                        rows[0][4] = "1"  # F never triggers and e needs two solves.
                    elif change=="restore":
                        last = [row for row in rows if row[0]=="map"][-1]
                        last[-2], last[-1] = last[-1], last[-2]
                    else:
                        rows[-1][-2 if change=="current" else -1] = "2e-12"
                    buffer = io.StringIO()
                    csv.writer(buffer).writerows(rows)
                    reject(path, buffer.getvalue())


if __name__ == "__main__":
    unittest.main()
