"""Check the MPI overlap protocol on a live small case and all saved batches."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(sys.argv.pop(1)).resolve()
DATA = ROOT / "evidence/overlap"
sys.path.insert(0, str(ROOT / "scripts"))
from overlap_report import audit, summarize
from overlap_run import kernel_body, mpi_run


class Records(unittest.TestCase):
    def test_reference_to_cold_symbol(self):
        symbol = "heat2d::detail::auto256(int)"
        cold = f"0000 <{symbol} [clone .cold]>:"
        main = f"0100 <{symbol}>:\n  js 0000 <{symbol} [clone .cold]>"
        self.assertEqual(kernel_body([cold, main], "auto256"), main)
        for broken in ([cold], [main, main]):
            with self.assertRaises(ValueError):
                kernel_body(broken, "auto256")

    def test_summary(self):
        batches = [(DATA, False, False, 60), (DATA / "confirm", True, False, 24)]
        batches.extend((DATA / "focus" / str(i), False, True, 4) for i in range(1, 6))
        for folder, confirm, focus, count in batches:
            results = summarize(folder, confirm, focus)
            self.assertEqual(len(results), count)
            with (folder / "summary.csv").open() as f:
                self.assertEqual(list(csv.DictReader(f)),
                                 [{k: str(v) for k, v in r.items()} for r in results])
            samples = {}
            with (folder / "ranks.csv").open() as f:
                for r in csv.DictReader(f):
                    key = int(r["n"]), int(r["p"]), r["variant"], int(r["profile"]), int(r["repeat"])
                    samples.setdefault(key, []).append(r)
            for row in results:
                n, p, name = row["n"], row["p"], row["variant"]

                def middle(v, profile):
                    return sorted(max(float(r["seconds"]) for r in samples[n, p, v, profile, i])
                                  for i in range(1, 6))[2]

                t = middle(name, 0)
                self.assertEqual(row["median_s"], t)
                self.assertEqual(row["speedup"], middle("blocking", 0)/t)
                self.assertEqual(row["vs_split"], middle("split", 0)/t)
                self.assertEqual(row["profile_s"], middle(name, 1))
                group = samples[n, p, name, 1, row["profile_repeat"]]
                original, = [r for r in group if int(r["rank"]) == row["profile_rank"]]
                self.assertEqual(float(original["seconds"]), row["profile_s"])
                for key in ("post_s", "wait_s", "compute_s"):
                    self.assertEqual(float(original[key]), row[key])

    def test_live_case_and_bad_records(self):
        cpus = sorted(os.sched_getaffinity(0))[:2]
        runs = [(23, 17, cpus)]
        rows = mpi_run(BUILD, *runs[0])
        self.assertEqual(len(audit(rows, runs)), 40)
        for key, value in (("rank", -1), ("cpu", -1), ("rows", 0), ("steps", 0), ("profile", 2),
                           ("position", 0), ("variant", "other"), ("repeat", 6), ("max_s", 10),
                           ("seconds", "nan"), ("max_abs_diff", 0.02), ("wait_s", 0.1),
                           ("post_s", 1e-12), ("compute_s", -1), ("missing", 0), ("duplicate", 0),
                           ("blocking_post", 0), ("missing_compute", 0)):
            with self.subTest(key=key):
                changed = [r.copy() for r in rows]
                if key == "missing":
                    changed.pop()
                elif key == "duplicate":
                    changed.append(rows[0])
                elif key == "blocking_post":
                    changed[-1]["post_s"] = "1e-12"
                elif key == "missing_compute":
                    changed[-1]["compute_s"] = "0"
                else:
                    changed[0][key] = value
                with self.assertRaises(ValueError):
                    audit(changed, runs)

    def test_invalid_exchange(self):
        p = subprocess.run(["mpirun", "-n", "1", BUILD / "heat2d_mpi", "--exchange", "typo"],
                           stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=30)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("expected blocking, immediate, split or overlap", p.stderr)


if __name__ == "__main__":
    unittest.main()
