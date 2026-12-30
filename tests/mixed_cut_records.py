"""Offline invariants for the paired direct campaigns and sparse rank traces."""
from collections import Counter, defaultdict
import csv
import gzip
from itertools import permutations
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_cut_report as r

DATA = ROOT/"evidence"/"mixed-cut"


class CutTests(unittest.TestCase):
    def test_balanced_jobs(self):
        for phase in r.PHASES:
            seqs = [s for _,_,s in r.plan(phase,False)]
            self.assertEqual(len(seqs),60)
            for k in range(0,60,20):
                for i in range(1,40):
                    pairs = [(s[i-1][0],s[i][0]) for s in seqs[k:k+20]]
                    self.assertCountEqual(pairs,permutations(r.MODES,2))
            visits = Counter()
            for j,_,cases in r.plan(phase,True):
                self.assertEqual(len(cases),40)
                self.assertEqual(Counter(m for m,_ in cases),{m:8 for m in r.MODES})
                for i in range(0,40,2):
                    (a,x),(b,y) = cases[i:i+2]
                    self.assertEqual(a,b)
                    self.assertEqual(min(x,y),-1)
                    visits[a,max(x,y),x<0] += 1
            self.assertEqual(visits,{(m,v,off):5 for m in r.MODES
                                     for v in range(8) for off in (False,True)})

    def test_arrival_in_each_phase(self):
        # Primary enters at 50, both have left by 64. The same cut takes
        # ten ns but contributes anywhere from zero to ten ns of peer wait.
        for w,parts in [(10,(10,10,10,10,0)),(25,(0,5,10,10,0)),(35,(0,0,5,10,0)),
                        (45,(0,0,0,5,0)),(50,(0,0,0,0,0)),(55,(0,0,0,0,5))]:
            e = r.Event(0,5,20,30,40,45,50,60,0,1,w,64)
            v = r.decompose(e)
            self.assertEqual(v[:4],(10,40,50-w,int(w<50)))
            self.assertEqual(v[4:9],parts)
            self.assertEqual(v[9:12],(60-max(50,w),4,(60-50+64-w)/2))
            self.assertEqual(v[12:17],(5,15,10,5,w-1))
            self.assertEqual(v[17],int(w>=40))
        for bad in (e._replace(peer_leave_ns=44),e._replace(edges_ns=28),
                    e._replace(test_ns=1),e._replace(peer_arrive_ns=62)):
            with self.assertRaises(ValueError):
                r.decompose(bad)

    def test_driver_signs(self):
        # Positive quantile savings use the wide baseline except for balance vs tuned.
        times = [[[x]*8 for x in (70,100,95,88,80)]]
        d = dict(r.estimate(times,[0]))
        self.assertEqual(d["median","balance_vs_tuned"],(10,12.5))
        self.assertEqual(d["p90","interaction"],(3,3))
        traces = {m:[(1,[(0,(1000*x,)*20)])]*80
                  for m,x in zip(r.MODES,(70,100,95,88,80))}
        tables = defaultdict(list)
        r.attribution("first",traces,tables)
        row = next(v for v in tables["drivers"] if v[1:3]==["done_us","interaction"])
        self.assertEqual(row[3:],[3.]*5)

    def test_damage(self):
        # Do not modify the archived campaign.
        with TemporaryDirectory() as tmp:
            dst = Path(tmp)/"first"
            shutil.copytree(DATA/"first",dst)
            f = dst/"records.csv"
            data = f.read_text()
            for bad in (data.replace(",-1,",",2,",1),data.replace(",0,0\n",",nan,0\n",1),
                        data.replace(",0,0\n",",1e-4,0\n",1),data+data.splitlines()[1]+"\n"):
                with self.assertRaises(ValueError):
                    f.write_text(bad)
                    r.load(Path(tmp),"first",False)
        with gzip.open(DATA/"first-probe"/"steps.csv.gz","rt") as f:
            rows = csv.reader(f)
            next(rows)
            batch = [next(rows) for _ in range(48)]
        job,slot,mode,_,step = batch[0][:5]
        for bad in (batch[:-1],batch[::-1],batch[1:]):
            with self.assertRaises(ValueError):
                r.samples(iter(bad),int(job),int(slot),mode,int(step)-1,1.)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            r.report(DATA,out)
            for k in r.HEADERS:
                name = k+".csv"
                self.assertEqual((out/name).read_bytes(),(DATA/name).read_bytes())


if __name__=="__main__":
    unittest.main()
