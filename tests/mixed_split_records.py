"""Offline verification of fixed-poll load split experiments."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import mixed_split_report as r

DATA = ROOT/"evidence"/"mixed-split"


class SplitTests(unittest.TestCase):
    def test_plan(self):
        for phase in r.PHASES:
            modes,visits = r.config(phase)
            n = len(modes)
            jobs = list(r.plan(phase))
            self.assertEqual(len(jobs),4*n)
            for block in (1,2):
                seqs = [s for _,b,s in jobs if b==block]
                self.assertEqual(len(seqs),2*n)
                for s in seqs:
                    self.assertEqual(len(s),n*visits)
                    self.assertTrue(all(a!=b for a,b in zip(s,s[1:])))
                for slot in zip(*seqs,strict=True):
                    self.assertCountEqual(slot,modes*2)
                for k in range(0,n*visits,n):
                    pairs = Counter()
                    for s in seqs:
                        visit = s[k:k+n]
                        self.assertCountEqual(visit,modes)
                        pairs.update(zip(visit,visit[1:]))
                    self.assertEqual(pairs,Counter({p:2 for p in permutations(modes,2)}))

    def test_selection(self):
        times = {m:[[10]*10] for m in r.GRID}
        times[r.GRID[0]] = [[1]*8+[11]*2]
        times[r.GRID[1]] = [[9]*10]
        chosen = list(r.verify_choice(times,r.GRID[1]))
        self.assertEqual(sum(a[-1] for a in chosen),1)
        with self.assertRaises(ValueError):
            list(r.verify_choice(times,r.GRID[0]))

    def test_axes(self):
        q = {f"direct-i{i}-o{o}":200-2*i+o-i*o for i in r.ROWS for o in r.ROWS}
        d = dict(r.contrasts(q))
        self.assertEqual(d["inner_4_vs_0"],24)
        self.assertEqual(d["outer_8_vs_0"],24)
        self.assertEqual(d["interaction_i4_o8"],32)

    def test_wrong_sweeps(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)/"poll.csv"
            lines = (DATA/p.name).read_text().splitlines()
            row = lines[9].split(",")
            self.assertEqual(row[0],r.GRID[0])
            row[3],row[5] = "97","1"
            lines[9] = ",".join(row)
            p.write_text("\n".join(lines)+"\n")
            with self.assertRaises(ValueError):
                r.verify_poll(p)

    def test_invalid_solve(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copytree(DATA/"screen",root/"screen")
            p = root/"screen"/"records.csv"
            lines = p.read_text().splitlines()
            for col,value in ((1,"2"),(3,"nan"),(5,"0.001"),(6,"1e-10")):
                row = lines[1].split(",")
                row[col] = value
                p.write_text("\n".join([lines[0],",".join(row),*lines[2:]])+"\n")
                with self.assertRaises(ValueError):
                    r.load(root,"screen")

    def test_mismatched_binary(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)/"data"
            shutil.copytree(DATA,root)
            p = root/"first"/"environment.txt"
            prefix,_ = p.read_text().rsplit("SHA256 ",1)
            p.write_text(prefix+"SHA256 "+"0"*64+"\n")
            with self.assertRaisesRegex(ValueError,"different binaries"):
                r.report(root,Path(tmp)/"out")

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            r.report(DATA,out)
            for name in ["choice.txt",*(key+".csv" for key in r.HEADERS)]:
                self.assertEqual((DATA/name).read_bytes(),(out/name).read_bytes(),name)


if __name__=="__main__":
    unittest.main()
