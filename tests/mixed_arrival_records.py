"""Offline tests for asymmetric row transfers, poll masks and paired traces."""
from collections import Counter
import csv
from itertools import permutations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import mixed_arrival_run as run
import mixed_arrival_report as r

DATA = ROOT/"evidence"/"mixed-arrival"


class ArrivalTests(unittest.TestCase):
    def test_plan(self):
        for phase in r.PHASES:
            for probe in (True,False):
                jobs = list(r.plan(phase,probe))
                self.assertEqual(len(jobs),24 if probe else 48)
                for b in range(1,2 if probe else 3):
                    sequences = []
                    offsets = Counter()
                    for _,block,cases in jobs:
                        if block!=b:
                            continue
                        self.assertEqual(len(cases),32)
                        labels = []
                        for a in range(0,32,2 if probe else 1):
                            m,offset = cases[a]
                            labels.append(m)
                            if probe:
                                other,second = cases[a+1]
                                self.assertEqual(m,other)
                                self.assertEqual((offset<0)+(second<0),1)
                                offsets[m,max(offset,second),offset<0] += 1
                            else:
                                self.assertEqual(offset,-1)
                        for i in range(0,len(labels),4):
                            self.assertCountEqual(labels[i:i+4],r.MODES)
                            if probe:
                                self.assertEqual(len({x for _,x in cases[i*2:i*2+8]}),2)
                        sequences.append(labels)
                    for slot in zip(*sequences,strict=True):
                        self.assertCountEqual(slot,r.MODES*6)
                    for k in range(len(sequences[0])-1):
                        self.assertCountEqual([tuple(x[k:k+2]) for x in sequences],
                                              list(permutations(r.MODES,2))*2)
                    if probe:
                        self.assertEqual(offsets,Counter({(m,k,o):6 for m in r.MODES
                            for k in range(8) for o in (True,False)}))

    def setUp(self):
        self.event = r.Event(0,10,40,60,80,90,100,125,0,1,50,127)
        self.polls = [(20,1),(20,1),(20,3),(20,0)]

    def test_observation_and_visibility(self):
        e = self.event
        self.assertEqual(r.observed(0,e,20,1),20)
        self.assertEqual(r.observed(1,e,20,1),60)
        self.assertEqual(r.observed(3,e,20,2),20)
        ranks,path = r.snapshot([e]*4,self.polls)
        self.assertEqual(path[:6],(60,0,40,0,100,27))
        self.assertEqual(path[8:13],(0,10,10,20,20))
        self.assertEqual(path[13:],(0,100,0,0))
        self.assertEqual(ranks[0][4],10)  # peer overlaps only half of Waitall
        self.assertEqual(ranks[1][13],100)
        self.assertEqual(ranks[0][13],0)

    def test_peer_is_last(self):
        polls = [(20,1),(21,3),(22,3),(23,2)]
        e = self.event
        ranks,path = r.snapshot([e,e,e,e._replace(peer_arrive_ns=115)],polls)
        self.assertEqual(path[:6],(23,37,40,15,115,12))
        self.assertEqual(path[8:13],(0,10,13,0,0))
        self.assertEqual(path[13:],(0,0,0,100))
        self.assertEqual(ranks[3][9:11],(0,15))
        self.assertEqual(ranks[3][4],0)

    def test_bad_event(self):
        e = self.event
        for rank,sweep,mask in ((0,20,2),(3,20,1),(1,20,-1),(2,41,1),(2,9,3)):
            with self.assertRaises(ValueError):
                r.observed(rank,e,sweep,mask)
        with self.assertRaises(ValueError):
            r.snapshot([e,e,e,e._replace(leave_ns=95)],self.polls)
        late = e._replace(begin_ns=21,posted_ns=22)
        with self.assertRaisesRegex(ValueError,"precedes neighbor"):
            r.snapshot([e,late,e,e],[(20,1),(25,1),*self.polls[2:]])

    def test_reordered_record(self):
        with self.assertRaisesRegex(ValueError,"reordered"):
            r.samples(iter([["1","2",r.MODES[0],"1","1"]+["0"]*14]),
                      1,2,r.MODES[0],0,1)

    def test_wrong_calls(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"poll.csv"
            with (DATA/path.name).open() as f:
                rows = list(csv.reader(f))
            rows[1][3],rows[4][3] = "95","97"
            with path.open("w",newline="") as f:
                csv.writer(f).writerows(rows)
            with self.assertRaises(ValueError):
                r.verify_poll(path)

    def test_busy_guest(self):
        # Sibling busy, then two unrelated CPUs busy, then the selected
        # worker busy, then idle. No real measurements or sleeps here.
        def frame(busy):
            return {f"cpu{i}":(40,0 if i in busy else 40) for i in range(4)}
        zeros = {f"cpu{i}":(0,0) for i in range(4)}
        stream = [row for active in ((1,),(2,3),(0,),()) for row in (zeros,frame(active))]
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"gate.csv"
            with (patch.object(run.os,"sched_getaffinity",return_value=set(range(4)),create=True),
                  patch.object(run,"activity",side_effect=stream),
                  patch.object(run.time,"sleep"),
                  patch.object(Path,"read_text",return_value="0-1")):
                self.assertEqual(run.guarded_window([0],path,1),(4,0,0))
            self.assertEqual(r.read(path,run.GATE)[0]["windows"],4)

    def test_paired_contrasts(self):
        e = self.event
        point = r.snapshot([e]*4,self.polls)
        traces = {m:[(1e-3,[point]),(2e-3,[point])] for m in r.MODES}
        traces[r.CANDIDATE] = traces[r.CANDIDATE][::-1]
        tables = {"reversal":[]}
        r.reversals("first",traces,tables)
        a = {row[3]:row[5] for row in tables["reversal"] if row[1]==r.CANDIDATE}
        self.assertEqual(a,dict(all=0,faster=1000,slower=-1000))

    def test_pooled_quantiles(self):
        # Use four groups and non-identical visits. A repeated job ID
        # in a bootstrap draw must contribute all its visits again.
        jobs = [[[1,3],[5,7],[9,11],[13,15]],[[2,4],[6,8],[10,12],[14,16]]]
        q = r.cells(jobs,[1,0,1])
        self.assertEqual(len(q),4)
        self.assertEqual(q[0],(2.5,4.0))
        self.assertEqual(q[-1],(14.5,16.0))

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            r.report(DATA,out)
            for key in r.HEADERS:
                p = key+".csv"
                self.assertEqual((out/p).read_bytes(),(DATA/p).read_bytes(),p)


if __name__=="__main__":
    unittest.main()
