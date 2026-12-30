"""Check hybrid balance evidence independently of the timing harness."""
import csv
import itertools
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "evidence/hybrid-balance"
sys.path.insert(0, str(ROOT / "scripts"))
import balance_report as report


class BalanceRecords(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, "-B", ROOT/"scripts/balance_report.py",
                            DATA, tmp, "--confirm"], check=True)
            for filename in ("summary.csv", "effects.csv", "confirm_summary.csv"):
                self.assertEqual((Path(tmp)/filename).read_bytes(), (DATA/filename).read_bytes())

    def test_matched_blocks(self):
        with (DATA/"effects.csv").open() as f:
            effects = list(csv.DictReader(f))
        with (DATA/"summary.csv").open() as f:
            summary = list(csv.DictReader(f))
        with (DATA/"confirm_summary.csv").open() as f:
            longer = list(csv.DictReader(f))
        self.assertEqual((len(summary), len(longer), len(effects)), (96, 16, 168))
        summary.extend(longer)
        for filename in ("timings.csv", "confirm.csv"):
            with (DATA/filename).open() as f:
                records = list(csv.DictReader(f))

            def key(row):
                return tuple(row[k] for k in report.KEY)

            for job, block in itertools.groupby(records, key):
                raw = list(block)
                seq = [[r["mode"] for r in raw if r["rank"] == "0" and r["repeat"] == str(i)]
                       for i in range(1, 9)]
                for pos in zip(*seq, strict=True):
                    self.assertCountEqual(pos, report.MODES)
                self.assertCountEqual([pair for row in seq for pair in zip(row, row[1:])],
                                      itertools.permutations(report.MODES, 2))
                times = {mode: [max(float(r["seconds"]) for r in raw
                                    if r["mode"] == mode and int(r["repeat"]) == i)
                                for i in range(1, 9)] for mode in report.MODES}
                for s in summary:
                    if key(s) == job:
                        self.assertAlmostEqual(float(s["median_ms"]), median(times[s["mode"]])*1000, 6)
                for e in effects:
                    if key(e) == job:
                        a, b = times[e["control"]], times[e["candidate"]]
                        ratios = [x/y for x, y in zip(a, b)]
                        self.assertAlmostEqual(float(e["paired_ratio"]), median(ratios), 8)
                        self.assertEqual(int(e["wins"]), sum(r > 1 for r in ratios))

    def test_invalid_and_optional_counters(self):
        with (DATA/"threads.csv").open() as f:
            header, *rows = csv.reader(f)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"threads.csv"
            for field, bad in [("rank", "2"), ("thread", "1"), ("rows", "127"),
                               ("mode", "weighted"), ("seconds", "nan"), ("max_s", "1e7"),
                               ("diff", "0.01"), ("ready", "0"), ("finish", "99"),
                               ("enabled_ns", "1"), ("misses", "-1"), ("cycles", str(2**53)),
                               ("missing", ""), ("duplicate", "")]:
                with self.subTest(field=field):
                    data = rows.copy()
                    if field == "missing":
                        data.pop()
                    elif field == "duplicate":
                        data.append(data[-1])
                    else:
                        data[0] = data[0].copy()
                        data[0][header.index(field)] = bad
                    report.save(path, header, data)
                    with self.assertRaises(ValueError):
                        report.load_file(path, True, True)
            for row in rows:
                row[header.index("enabled_ns"):header.index("diff")] = ["0"]*6
            report.save(path, header, rows)
            self.assertEqual(len(report.load_file(path, True, False)), 12)
            with self.assertRaises(ValueError):
                report.load_file(path, True, True)


if __name__ == "__main__":
    unittest.main()
