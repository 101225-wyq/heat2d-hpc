"""Offline checks of paired steps, role changes and the complete campaign."""
from collections import Counter
import csv
from itertools import permutations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import mixed_handoff_report as r
from mixed_arrival_report import Event, snapshot, verify_poll

DATA = ROOT/"evidence"/"mixed-handoff"


class HandoffTests(unittest.TestCase):
    def test_offsets(self):
        pairs = []
        for offset in range(8):
            s = r.adjacent(offset)
            self.assertEqual(len(s),22 if offset==7 else 24)
            pairs.extend(zip(s[::2],s[1::2],strict=True))
        self.assertCountEqual(pairs,[(i,i+1) for i in range(1,96)])

    def test_balance(self):
        for phase in r.PHASES:
            for probe in (True,False):
                jobs = list(r.plan(phase,probe))
                self.assertEqual(len(jobs),24 if probe else 48)
                for at in range(0,len(jobs),24):
                    patterns = []
                    offsets = Counter()
                    for _,_,cases in jobs[at:at+24]:
                        self.assertEqual(len(cases),32)
                        labels = [m for m,x in cases if x<0]
                        for k in range(0,len(labels),4):
                            self.assertCountEqual(labels[k:k+4],r.MODES)
                            if probe:
                                visit = cases[2*k:2*k+8]
                                self.assertEqual(len({v for _,v in visit}),2)
                                for i in range(0,8,2):
                                    (m,x),(other,y) = visit[i:i+2]
                                    self.assertEqual((m,min(x,y)),(other,-1))
                                    offsets[m,max(x,y),x<0] += 1
                        patterns.append(labels)
                    for slot in zip(*patterns,strict=True):
                        self.assertCountEqual(slot,r.MODES*6)
                    for k in range(len(patterns[0])-1):
                        self.assertCountEqual([tuple(p[k:k+2]) for p in patterns],
                                              list(permutations(r.MODES,2))*2)
                    if probe:
                        self.assertEqual(offsets,Counter({(m,k,o):6 for m in r.MODES
                            for k in range(8) for o in (True,False)}))

    def setUp(self):
        # Rank 0's peer starts the next step before its own primary exits.
        p = Event(0,10,40,60,80,90,100,130,0,1,50,120)
        self.prev = [p,p,p,p._replace(arrive_ns=110,leave_ns=136,peer_leave_ns=115)]
        c = Event(132,155,200,210,215,220,225,230,0,123,215,235)
        self.now = [c,c,c,c._replace(begin_ns=141)]
        self.polls = [(170,1),(171,1),(172,3),(173,2)]
        self.path = snapshot(self.now,self.polls)[1]

    def test_signed(self):
        point,lanes,late,source = r.transition(self.prev,self.now,self.path)
        self.assertEqual((late,source),(3,1))
        self.assertEqual(lanes[1],(100,20,0,3))
        self.assertEqual(point[:7],(10,-15,21,2,18,69,87))
        self.assertEqual(point[11:16],(9,23,16,29,10))
        self.assertEqual(point[16:18],(0,10))
        self.assertEqual(point[-4:],(0,100,100,100))

    def test_prior_order_can_reverse(self):
        self.prev[0] = self.prev[0]._replace(begin_ns=8,peer_begin_ns=9)
        point,_,_,_ = r.transition(self.prev,self.now,self.path)
        self.assertEqual(point[16:18],(-8,18))
        self.assertEqual(sum(point[16:18]),point[0])

    def test_same_lane_overrun(self):
        self.now[3] = self.now[3]._replace(begin_ns=135)
        with self.assertRaisesRegex(ValueError,"handoff"):
            r.transition(self.prev,self.now,self.path)

    def test_invalid_receipt(self):
        with self.assertRaisesRegex(ValueError,"inconsistent"):
            r.transition(self.prev,self.now,(86,*self.path[1:]))
        with self.assertRaisesRegex(ValueError,"mask"):
            snapshot(self.now,[(170,2),*self.polls[1:]])

    def test_missing_second_step(self):
        mode = r.MODES[0]
        rows = [["1","2",mode,str(i),"1",*map(str,e),"20",str(mask)]
                for i,(e,(_,mask)) in enumerate(zip(self.prev,self.polls))]
        with self.assertRaisesRegex(ValueError,"missing"):
            r.samples(iter(rows),1,2,mode,0,1)

    def test_polling(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)/"poll.csv"
            with (DATA/p.name).open() as f:
                rows = list(csv.reader(f))
            rows[13][3],rows[14][3] = "97","191"
            with p.open("w",newline="") as f:
                csv.writer(f).writerows(rows)
            with self.assertRaises(ValueError):
                verify_poll(p,r.MODES)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            r.report(DATA,out)
            for key in r.HEADERS:
                p = key+".csv"
                self.assertEqual((out/p).read_bytes(),(DATA/p).read_bytes(),p)


if __name__=="__main__":
    unittest.main()
