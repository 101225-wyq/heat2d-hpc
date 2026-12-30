"""Cross-check the binding design and reconstruct tail counts from raw observations."""
from collections import Counter, defaultdict
import csv
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from mixed_pin_run import CPUS, binding, design, focus_design
from mixed_pin_report import load, report

DATA = ROOT/"evidence"/"mixed-pin"


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class PinTests(unittest.TestCase):
    def test_design(self):
        for mask in range(8):
            order = binding(mask)
            self.assertCountEqual(order, CPUS)
            for i, cpu in enumerate(order):
                rank, role = divmod(i, 2)
                self.assertEqual(cpu//4, rank ^ (mask//2))
                self.assertEqual((cpu//2) % 2, (role + mask) % 2)
        for worker in range(8):
            self.assertCountEqual([binding(m)[worker] for m in range(8)], CPUS)
        for mask, cpus in ((10, CPUS), (-1, CPUS), (1, (0,)*8)):
            with self.assertRaises(ValueError):
                binding(mask, cpus)
        for repeat in (False, True):
            jobs = design(repeat)
            self.assertEqual(list(jobs), list(range(1, 129)))
            self.assertEqual(len({(pos, m, first) for _, pos, m, first in jobs.values()}), 128)
            self.assertEqual(len({(b, m) for b, _, m, _ in jobs.values()}), 128)
            adjacent = Counter((jobs[j][2], jobs[j+1][2]) for j in jobs if j%8)
            self.assertEqual(sorted(adjacent.values()), [2]*56)

    def test_focus_design(self):
        self.assertEqual(binding(8), [12, 14, 4, 6, 8, 10, 0, 2])
        self.assertEqual(binding(9), [0, 14, 4, 6, 8, 10, 12, 2])
        jobs = focus_design()
        self.assertEqual(list(jobs), list(range(1, 97)))
        positions = Counter((p, m, f) for b, p, m, f in jobs.values())
        self.assertEqual(sorted(positions.values()), [3]*32)
        adjacent = Counter((jobs[j][2], jobs[j+1][2]) for j in jobs if j%4)
        self.assertEqual(sorted(adjacent.values()), [6]*12)
        self.assertEqual(len({(b, m) for b, _, m, _ in jobs.values()}), 96)

    def test_replay(self):
        for name in ("first", "repeat", "focus"):
            focus = name == "focus"
            src = DATA/name
            with TemporaryDirectory() as tmp:
                out = Path(tmp)
                report(src, out, name == "repeat", focus=focus)
                n = 4 if focus else 8
                for table, count in (("summary", 2*n), ("cells", 16*n),
                                     ("traces", 768 if focus else 1024),
                                     ("effects", 4*n), ("factors", 132)):
                    filename = table+".csv"
                    saved = rows(src/filename)
                    self.assertEqual(len(saved), count)
                    for a, b in zip(saved, rows(out/filename), strict=True):
                        self.assertEqual(a.keys(), b.keys())
                        for k in a:
                            if a[k] != b[k]:
                                self.assertAlmostEqual(float(a[k]), float(b[k]), places=9)

            raw, workers = rows(src/"records.csv"), rows(src/"workers.csv")
            groups = defaultdict(list)
            for i, r in enumerate(raw):
                w = workers[8*i:8*i+8]
                # Recover the original mask independently from rank 0 thread 0.
                if focus:
                    # 0 and 9 differ only on peers. 6 and 8 differ on inner ranks.
                    if w[0]["cpu"] == "0":
                        m = 0 if w[1]["cpu"] == "2" else 9
                    else:
                        m = 6 if w[2]["cpu"] == "8" else 8
                else:
                    m = int(w[0]["cpu"])//2
                groups[r["layout"], m].append((r, w))
            def job_medians(group):
                samples = defaultdict(list)
                width = 4 if focus else 8
                for trial, _ in group:
                    samples[(int(trial["block"])-1)//width].append(float(trial["advance_s"]))
                return {k: median(v) for k, v in samples.items()}

            counts, normalized = Counter(), Counter()
            for r in rows(src/"summary.csv"):
                layout, mask = r["layout"], int(r["mask"])
                g = groups[layout, mask]
                self.assertEqual(len(g), (24 if focus else 16)*(6 if layout == "DRNR" else 2))
                times = sorted(1000*float(v["advance_s"]) for v, _ in g)
                self.assertAlmostEqual(float(r["median_ms"]), median(times))
                base, current = job_medians(groups[layout, 0]), job_medians(g)
                self.assertEqual(current.keys(), base.keys())
                self.assertEqual(int(r["job_wins"]), sum(current[k] < base[k] for k in current))
                q = .9*(len(g)-1)
                j = int(q)
                self.assertAlmostEqual(float(r["p90_ms"]), times[j]+(q-j)*(times[j+1]-times[j]))
                limit = {96: 10, 32: 4, 144: 15, 48: 5}[len(g)]
                tail = sorted(g, key=lambda item: float(item[0]["profile_s"]))[-limit:]
                for _, w in tail:
                    for counter, scale in ((counts, False), (normalized, True)):
                        def metric(v):
                            work = int(v["independent_rows"])+int(v["edge_rows"])
                            return float(v["compute_s"])/(work if scale else 1)

                        slow = max(w, key=metric)
                        counter[layout, mask, slow["rank"], slow["thread"], slow["cpu"]] += 1
            for f in rows(src/"factors.csv"):
                if f["group"] != "tail":
                    continue

                def aggregate(results):
                    total = 0
                    for (label, mask, rank, thread, cpu), number in results.items():
                        values = dict(rank=rank, thread=thread, cpu=cpu,
                                      worker=str(int(rank)*2+int(thread)))
                        if label == f["layout"] and values[f["factor"]] == f["value"]:
                            total += number
                    return total

                self.assertEqual(int(f["hits"]), aggregate(counts))
                self.assertEqual(int(f["row_hits"]), aggregate(normalized))
            for c in rows(src/"cells.csv"):
                key = c["layout"], int(c["mask"]), c["rank"], c["thread"], c["cpu"]
                self.assertEqual(int(c["tail_hits"]), counts[key])
                self.assertEqual(int(c["row_tail_hits"]), normalized[key])

    def test_reject(self):
        with self.assertRaises(ValueError):
            load(DATA/"first", True)
        with self.assertRaises(ValueError):
            load(DATA/"first", cpus=CPUS[::-1])
        src = DATA/"first"
        # A wrong placement in the last repetition of a job must not slip through.
        for name, line, key, value in (("workers", 63, "cpu", "0"), ("records", 5, "slot", "4"),
                                        ("records", 0, "profile_previous", "1e-5")):
            with TemporaryDirectory() as tmp:
                out = Path(tmp)
                for filename in ("jobs", "workers", "records"):
                    new = out/(filename+".csv")
                    original = src/new.name
                    if name != filename:
                        new.write_bytes(original.read_bytes())
                        continue
                    raw = rows(original)
                    raw[line][key] = value
                    with new.open("w", newline="") as f:
                        writer = csv.DictWriter(f, fieldnames=raw[0].keys())
                        writer.writeheader()
                        writer.writerows(raw)
                with self.assertRaises(ValueError):
                    load(out)


if __name__ == "__main__":
    unittest.main()
