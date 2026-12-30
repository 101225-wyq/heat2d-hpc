"""Check pinned smoke runs and refuse corrupt OpenMP benchmark records."""
import csv
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(sys.argv.pop(1)).resolve()
sys.path.insert(0, str(ROOT / "scripts"))
from omp_scale_run import run
from omp_scale_report import summary


class Scaling(unittest.TestCase):
    def test_small(self):
        cpus = sorted(os.sched_getaffinity(0))[:2]
        for count in (2, 5):
            rows = run(BUILD, 23, count, "spread", cpus)
            self.assertEqual(len(rows), 25)
            for r in rows:
                self.assertEqual(int(r["threads"]), len(cpus))
                self.assertLessEqual(float(r["max_abs_diff"]), 1e-12)
        self.assertEqual(len(run(BUILD, 23, 5, "serial", cpus[:1])), 10)

    def test_metrics(self):
        rows = summary(ROOT / "evidence/omp-scale")
        self.assertEqual(len(rows), 126)
        for r in rows:
            if r["variant"] == "stream":
                self.assertIsNone(r["speedup"])
                self.assertAlmostEqual(r["stream_gbs"] * r["median_s"] * 1e9,
                                       16 * (r["n"]+2)**2 * r["steps"], delta=1e-5)
            elif r["placement"] != "serial":
                self.assertAlmostEqual(r["speedup"] * r["median_s"], r["serial_s"])
                self.assertAlmostEqual(r["efficiency"] * r["threads"], r["speedup"])
                if r["threads"] == 1:
                    self.assertEqual(r["vs_own_one"], 1)

    def test_long_schedule(self):
        rows = summary(ROOT / "evidence/omp-scale/confirm", confirm=True)
        self.assertEqual(len(rows), 51)
        for r in rows:
            self.assertEqual(r["steps"], {1024: 384, 2048: 96, 3072: 48}[r["n"]])
            self.assertIsNone(r["vs_own_one"])
            if r["placement"] == "spread":
                self.assertIn(r["threads"], (8, 16, 32))

    def test_rejection(self):
        source = ROOT / "evidence/omp-scale"
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            shutil.copyfile(source / "siblings.json", folder / "siblings.json")
            text = (source / "timings.csv").read_text()
            for key, val in (("cpus", "0"), ("steps", 0), ("seconds", "nan"),
                             ("position", 0), ("max_abs_diff", "1e-7"), ("threads", 3),
                             ("missing", None), ("duplicate", None)):
                with self.subTest(key=key):
                    reader = csv.DictReader(text.splitlines())
                    rows = list(reader)
                    if key == "missing":
                        rows.pop()
                    elif key == "duplicate":
                        rows.append(rows[-1])
                    else:
                        rows[-1][key] = val
                    with (folder / "timings.csv").open("w") as f:
                        writer = csv.DictWriter(f, reader.fieldnames)
                        writer.writeheader()
                        writer.writerows(rows)
                    with self.assertRaises(ValueError):
                        summary(folder)


if __name__ == "__main__":
    unittest.main()
