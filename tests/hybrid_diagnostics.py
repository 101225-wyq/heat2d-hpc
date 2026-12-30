"""Audit timing reductions, field tolerance, phase accounting and controls."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "evidence/hybrid-wait"
sys.path.insert(0, str(ROOT / "scripts"))
from hybrid_report import summarize, COLUMNS


class DiagnosticRecords(unittest.TestCase):
    def test_replay(self):
        output = subprocess.check_output([sys.executable, "-B", ROOT / "scripts/hybrid_report.py", DATA])
        self.assertEqual(output, (DATA / "summary.csv").read_bytes())
        results = [dict(zip(COLUMNS, row)) for row in summarize(DATA / "ranks.csv")]
        self.assertEqual(len(results), 72)
        with (DATA / "ranks.csv").open() as f:
            raw = list(csv.DictReader(f))
        self.assertEqual(len(raw), 2520)
        for row in results:
            samples = [x for x in raw if x["variant"] == row["mode"] and
                       all(x[k] == str(row[k]) for k in COLUMNS[:5])]
            slowest = [max(float(x["seconds"]) for x in samples if int(x["repeat"]) == i)
                       for i in range(1, 6)]
            self.assertEqual(row["median_ms"], 1000*sorted(slowest)[2])
            self.assertEqual(row["ready_us"] == 0, row["mode"] == "overlap")
            self.assertAlmostEqual(row["useful_GBs"]*row["median_ms"],
                                   16*row["n"]**2*row["steps"]/1e6)

    def test_reject(self):
        with (DATA / "ranks.csv").open() as f:
            original = list(csv.reader(f))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ranks.csv"
            for field, value in [("rank", "1"), ("variant", "baseline"), ("threads", "1"),
                                 ("iterations", "0"), ("max_s", "1e6"), ("seconds", "nan"),
                                 ("max_abs_diff", "1e-3"), ("exchange_s", "1"),
                                 ("finish_s", "1e6"), ("ready_s", "1e-6"),
                                 ("missing", ""), ("duplicate", "")]:
                with self.subTest(field=field):
                    rows = [r[:] for r in original]
                    if field == "missing":
                        rows.pop()
                    elif field == "duplicate":
                        rows.append(rows[-1])
                    else:
                        target = (next(r for r in rows if "p_overlap" in r)
                                  if field in ("finish_s", "ready_s") else rows[1])
                        target[rows[0].index(field)] = value
                    with path.open("w", newline="") as f:
                        csv.writer(f).writerows(rows)
                    with self.assertRaises(ValueError):
                        summarize(path)


if __name__ == "__main__":
    unittest.main()
