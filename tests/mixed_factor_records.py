"""Check the factorial design, effect signs, and integrity of the archived jobs."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_factor_report as r

DATA = ROOT/"evidence"/"mixed-factor"


class FactorTests(unittest.TestCase):
    def test_positions_and_predecessors(self):
        modes = r.MODES
        self.assertNotEqual(list(r.design("first")), list(r.design("repeat")))
        for phase in r.PHASES:
            jobs = list(r.design(phase))
            self.assertEqual([j for j,_,_ in jobs],list(range(1,61)))
            for b in range(1,4):
                seqs = [seq for _,block,seq in jobs if block==b]
                self.assertEqual(len(seqs),20)
                for seq in seqs:
                    self.assertEqual(len(seq),40)
                    for i in range(0,40,5):
                        self.assertCountEqual(seq[i:i+5],modes)
                for i in range(40):
                    self.assertEqual(Counter(s[i] for s in seqs), {m:4 for m in modes})
                    if i:
                        pairs = [(s[i-1],s[i]) for s in seqs]
                        self.assertCountEqual(pairs,permutations(modes,2))

    def test_interaction(self):
        self.assertEqual(r.stats(range(1,11)),(5.5,9.1))
        self.assertEqual(r.contrasts(150,100,95,88,80),dict(
            cut=5,face=12,both=20,interaction=3,cut_after_face=8,face_after_cut=15,
            main_cut=6.5,main_face=13.5,wide_vs_direct=50,tuned_vs_direct=70))
        x = r.contrasts(101,100,95,88,95)
        self.assertEqual(x["interaction"],-12)
        self.assertEqual(x["main_cut"]+x["main_face"],x["both"])
        times = [[[v]*r.REPEATS for v in (150,100,95,88,80)]]
        result = dict(r.evaluate(times,[0]))
        self.assertEqual(result["p90","interaction"],(3,3))
        self.assertAlmostEqual(result["median","tuned_vs_direct"][1],100*70/150)

    def test_malformed_records(self):
        with TemporaryDirectory() as tmp:
            src = Path(tmp)
            dst = src/"first"
            shutil.copytree(DATA/"first",dst)
            for file,changes in (
                ("environment.txt", [lambda s:s.replace("SHA256","invalid"),
                                     lambda s:s.replace("K=16","K=32")]),
                ("jobs.csv", [lambda s:s[:s.rfind("\n",0,-1)+1]]),
                ("records.csv", [lambda s:s.replace("slot","wrong"),
                                 lambda s:s.replace("1,1,","1,2,",1),
                                 *(lambda s,v=v:s.replace(",0,0\n",f",{v},0\n",1)
                                   for v in ("nan","-1","0.0001"))])):
                path = dst/file
                data = path.read_text()
                for change in changes:
                    with self.subTest(file=file), self.assertRaises(ValueError):
                        path.write_text(change(data))
                        r.load(src,"first")
                path.write_text(data)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            r.report(DATA,Path(tmp))
            for name in ("summary.csv","effects.csv","blocks.csv"):
                self.assertEqual((DATA/name).read_bytes(),(Path(tmp)/name).read_bytes())


if __name__=="__main__":
    unittest.main()
