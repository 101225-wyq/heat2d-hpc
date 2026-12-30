"""Offline guards for cross-clock joins and the three-kernel comparison."""
from collections import Counter, deque
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_irq_report as r
from mixed_irq_run import LEVELS

DATA = ROOT/"evidence"/"mixed-irq"


class IrqTests(unittest.TestCase):
    def test_balance(self):
        for phase in ("profile","replica","first","repeat"):
            plan = list(r.design(phase))
            if phase in ("profile","replica"):
                cases = [(m,l) for m in r.OBSERVED for l in LEVELS]
                self.assertEqual(Counter(k for _,k,_ in plan), {k:3 for k in range(16)})
            else:
                cases = r.MODES
            for _,_,seq in plan:
                self.assertEqual(Counter(seq), {k:4 for k in cases})
            for col in zip(*(s for _,_,s in plan),strict=True):
                self.assertEqual(Counter(col), {k:len(plan)//len(cases) for k in cases})

    def test_clock_bounds(self):
        # Offsets need not be near zero, even on one machine.
        times = [100,100000100]
        center = 1_260_000_000
        intervals = [(center-600,center+100),(center-300,center+800)]
        self.assertEqual(r.clock_bounds((times,intervals),200),(center+100,r.LIMIT+700))
        for t in (99,times[-1]):
            with self.assertRaises(ValueError):
                r.clock_bounds((times,intervals),t)
        with self.assertRaises(ValueError):
            r.clock_bounds((times,[intervals[0],(1,100)]),200)

    def test_irq_bracket(self):
        rows = [(10,20,25,*([5]*56)),(30,40,45,*([7]*56)),(50,60,65,*([8]*56))]
        self.assertEqual(r.irq_window(rows,7,36,41),(55,*([3]*7)))
        self.assertEqual(r.irq_window(rows,2,45,50),(35,*([1]*7)))
        with self.assertRaises(ValueError):
            r.irq_window(rows,1,24,26)
        with self.assertRaises(ValueError):
            r.irq_window(rows,1,38,52)
        key = ["1","2","direct","watch"]
        bad = [key+list(map(str,v)) for v in rows]
        bad[1][-1] = "0"
        with self.assertRaises(ValueError):
            r.take_irq(deque(bad),key)

    def test_anchor_identity(self):
        r.check_anchor((200,1200,201,205),(100,1100,101,105),1000,2000)
        for times in ((200,999,201,205),(200,1099,201,205),(103,1200,104,205)):
            with self.assertRaises(ValueError):
                r.check_anchor(times,(100,1100,101,105),1000,2000)

    def test_pdh_outer_and_stale(self):
        values = [r.Host(i+1,10*i,10*i+3,0,i,i,i,base,i,i,i,i)
                  for i,base in enumerate((10,10,20,20,30))]
        host = ({0:values}, [v.before_ns for v in values], [v.after_ns for v in values])
        self.assertEqual(r.host_window(host,0,15,22,0)[:3],(1,5,43))
        with self.assertRaises(ValueError):
            r.host_window(host,0,2,5,0)
        with self.assertRaises(ValueError):
            r.host_window(host,0,24,45,0)

    def test_host_identity(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            with r.gzip.open(path/"host.csv.gz","wt",newline="") as f:
                out = csv.writer(f)
                out.writerow(r.COLUMNS)
                for j in range(2):
                    for cpu in r.CPUS:
                        out.writerow([j+1,j*10+1,j*10+3,cpu,*([1-j]*8)])
            with self.assertRaisesRegex(ValueError, "reset"):
                r.host_data(path)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            r.report(DATA,out)
            from mixed_host_cost import report as cost_report
            cost_report(DATA/"cost",out)
            tables = list(out.glob("*.csv"))
            self.assertEqual(len(tables), 14)
            for file in tables:
                self.assertEqual(file.read_bytes(), (DATA/file.name).read_bytes(), file.name)
            with (out/"controls.csv").open() as f:
                self.assertEqual(Counter(x["kind"] for x in csv.DictReader(f)),
                                 {"paused":8,"cycles":8})


if __name__=="__main__":
    unittest.main()
