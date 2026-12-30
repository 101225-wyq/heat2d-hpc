"""Check timing identities, censoring, direction masks and the archived campaign."""
from collections import Counter
import csv
from itertools import permutations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import mixed_onset_report as r
from mixed_arrival_report import Event, verify_poll

DATA = ROOT/"evidence"/"mixed-onset"


def frame(step,origins):
    events,posts,polls = [],[],[]
    for i,b in enumerate(origins):
        events.append(Event(b,b+5,b+13,b+14,b+15,b+16,b+17,b+21,0,b+1,b+18,b+20))
        posts.append((b+2,b+3,b+8))
        polls.append((b+10,(1,3,3,2)[i]))
    return r.Frame(step,events,polls,posts)


def records():
    data = []
    for n in range(1,17):
        row = frame(n,[100*(n-1)]*4)
        for i,e in enumerate(row.events):
            counters = [1530,1528,0,0]*2 if n==16 else [0]*8
            data.append(list(map(str,[1,2,r.MODES[0],i,n,*e,*row.polls[i],
                                      *row.posts[i],*counters])))
    return data


class OnsetTests(unittest.TestCase):
    def test_offsets(self):
        windows = [r.window(i) for i in range(8)]
        self.assertTrue(all(len(w)==16 for w in windows))
        self.assertEqual({n for w in windows for n in w},set(range(1,97)))
        self.assertEqual({n for w in windows for n in w[:-1]},set(range(1,96)))
        with self.assertRaises(ValueError):
            r.window(8)

    def test_plan(self):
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

    def test_censored(self):
        frames = [frame(1,[0,20000,0,0]),frame(2,[50000]*4),
                  frame(3,[60000,80000,61000,62000])]
        self.assertEqual(r.crossing(frames,20),("left",None))
        self.assertEqual(r.crossing(frames,30),("clear",None))
        self.assertEqual(r.crossing(frames[1:],20)[1].step,3)

    def test_signed(self):
        a = frame(1,[9000,0,10000,1000])
        b = frame(2,[20000,40000,21000,22500])
        label,jump = r.crossing([a,b],20)
        self.assertEqual(label,"cross")
        self.assertEqual((jump.early,jump.late,jump.prior,jump.inherited),(0,1,10000,-9000))
        self.assertEqual(jump.parts[-1],29000)
        self.assertEqual(sum(jump.parts)+jump.inherited,jump.spread)
        run = r.Run(1,2,0,[a,b],[(100,98,0,0)]*8)
        self.assertEqual(r.late_role(run,jump),(.001,.017,.017,.001,.002,.002))
        with self.assertRaisesRegex(ValueError,"nonconsecutive"):
            r.jump(a,b._replace(step=3))

    def test_send_bounds(self):
        self.assertEqual([[r.sends_down(m,i) for i in (1,2)] for m in r.MODES],
                         [[False,False],[True,False],[False,True],[True,True]])
        f = frame(1,[0,8,0,0])
        # The first send can match before its return. The second has
        # not even started by the receiver's sweep.
        self.assertEqual(r.edge(r.MODES[0],f,1,0),(1,False,False,False,False))
        with self.assertRaisesRegex(ValueError,"before possible"):
            r.edge(r.MODES[1],f,1,0)
        f.polls[0] = (10,0)
        self.assertEqual(r.edge(r.MODES[1],f,1,0),(2,True,True,False,False))
        self.assertEqual(r.edge(r.MODES[0],f,1,0),(1,True,False,False,True))
        self.assertEqual(r.edge(r.MODES[1],f,0,1)[0],2)

    def test_neighbor_wait_bound(self):
        # Rank 1 starts at 11. Its second send cannot begin before 14.
        # Rank 0's receive wait spans [13,14]. No further step is available.
        f = frame(1,[0,11,0,0])
        f.polls[0] = (10,0)
        f.polls[2] = (10,1)
        run = r.Run(1,1,0,[f],[])
        event = r.Jump(1,0,1,0,0,11,())
        links = list(r.follow(r.MODES[1],run,event))
        self.assertEqual(links[0],(1,0,2,1,1,0,.001,.001,.011,""))
        self.assertEqual(links[1][6],0)

    def parse(self,rows):
        return r.samples(iter(rows),1,2,r.MODES[0],0,1)

    def test_window(self):
        run = self.parse(records())
        self.assertEqual(len(run.frames),16)
        self.assertEqual(run.counters,[(1530,1528,0,0)]*8)
        for key,bad in (("step",3),("first_send_ns",101),("done_mask",2),
                        ("main_wall_ns",1),("pre_test_ns",3)):
            rows = records()
            rows[0][r.EVENTS.index(key)] = str(bad)
            with self.assertRaises(ValueError,msg=key):
                self.parse(rows)
        with self.assertRaises(ValueError):
            self.parse(records()[:-1])

    def test_cpu(self):
        rows = records()
        rows[-1][r.EVENTS.index("main_involuntary")] = "2"
        self.assertTrue(r.switched(self.parse(rows)))
        rows[-1][r.EVENTS.index("peer_wall_ns")] = "1518"
        with self.assertRaisesRegex(ValueError,"thread counter"):
            self.parse(rows)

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
