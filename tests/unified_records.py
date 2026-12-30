"""Verify the reductions and the distinction between scaling and diagnostic runs."""
import csv
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(sys.argv.pop(1)).resolve()
DATA = ROOT / "evidence/unified"
sys.path.insert(0, str(ROOT / "scripts"))
from unified_report import audit, summarize
from unified_run import mpi_run


class Records(unittest.TestCase):
    def test_rank_max_and_components(self):
        for confirm, folder in ((False, DATA), (True, DATA / "confirm")):
            rows, phases = summarize(folder, confirm)
            self.assertEqual(len(rows), 42 if confirm else 96)
            self.assertEqual(len(phases), 6 if confirm else 15)
            with (folder / "ranks.csv").open() as f:
                original = list(csv.DictReader(f))
            for r in rows:
                self.assertAlmostEqual(r["serial_s"], r["median_s"] * r["speedup"])
                if r["variant"] != "mpi_simd":
                    continue
                times = [max(float(a["seconds"]) for a in original
                             if int(a["n"]) == r["n"] and int(a["p"]) == r["p"]
                             and a["variant"] == "mpi_simd" and int(a["repeat"]) == i)
                         for i in range(1, 6)]
                self.assertEqual(r["median_s"], sorted(times)[2])
            for r in phases:
                self.assertAlmostEqual(r["profile_s"], r["compute_s"]+r["exchange_s"]+r["other_s"])
                sample, = [a for a in original if int(a["n"]) == r["n"] and int(a["p"]) == r["p"]
                           and a["variant"] == "profile" and int(a["repeat"]) == r["repeat"]
                           and int(a["rank"]) == r["rank"]]
                self.assertEqual(float(sample["seconds"]), r["profile_s"])
                self.assertEqual(float(sample["max_s"]), r["profile_s"])
                self.assertEqual(float(sample["exchange_s"]), r["exchange_s"])
                self.assertEqual(float(sample["compute_s"]), r["compute_s"])

    def test_reject_bad_samples(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            for name in ("siblings.json", "local.csv", "ranks.csv"):
                shutil.copyfile(DATA / name, folder / name)
            for key, value in (("rank", -1), ("rows", 0), ("cpu", -1), ("max_s", 0),
                               ("seconds", "nan"), ("iterations", 0), ("max_abs_diff", 0.1),
                               ("exchange_s", 1e8), ("compute_s", -1),
                               ("missing", None), ("duplicate", None), ("threads", 0)):
                with self.subTest(key=key):
                    name = "local.csv" if key == "threads" else "ranks.csv"
                    with (DATA / name).open() as f:
                        reader = csv.DictReader(f)
                        rows = list(reader)
                    if key == "missing":
                        rows.pop()
                    elif key == "duplicate":
                        rows.append(rows[1])
                    else:
                        row = next(r for r in rows if r["variant"] == "profile") if name == "ranks.csv" else rows[0]
                        row[key] = value
                    with (folder / name).open("w") as f:
                        writer = csv.DictWriter(f, reader.fieldnames)
                        writer.writeheader()
                        writer.writerows(rows)
                    with self.assertRaises(ValueError):
                        audit(folder, False)
                    shutil.copyfile(DATA / name, folder / name)

    def test_end_to_end(self):
        cpus = sorted(os.sched_getaffinity(0))[:2]
        rows = mpi_run(BUILD, 23, 17, cpus)
        self.assertEqual(len(rows), len(cpus)*20)
        for r in rows:
            self.assertLessEqual(float(r["max_abs_diff"]), 1e-12)
            self.assertLessEqual(float(r["seconds"]), float(r["max_s"]))
            if r["variant"] == "profile":
                self.assertGreater(float(r["compute_s"]), 0)
            else:
                self.assertEqual(float(r["compute_s"]), 0)


if __name__ == "__main__":
    unittest.main()
