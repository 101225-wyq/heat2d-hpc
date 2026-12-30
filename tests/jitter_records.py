"""Validate saved placement controls plus adversarial CPU and load records."""
import csv
import json
from pathlib import Path
from statistics import median
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import jitter_report as report
from balance_report import save
from stability_run import LOAD, scores, screen_jobs

DATA = Path(__file__).resolve().parents[1]/"evidence/hybrid-stability"


class JitterRecords(unittest.TestCase):
    def test_archive(self):
        rows, loads = report.summarize(DATA/"screen")
        self.assertEqual((len(rows), len(loads)), (16, 12))
        self.assertTrue(all(r[2] == 32 for r in rows))
        saved = {r[0]: r for r in rows if r[1] == "lite"}
        self.assertEqual(saved["historical"][12:], (20, 72, 8))
        for name, gap, spread, _ in scores(DATA/"screen"):
            self.assertEqual(saved[name][10:12], (gap, spread))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"jitter.csv"
            save(path, report.HEADER, rows)
            self.assertEqual(path.read_bytes(), (DATA/"jitter.csv").read_bytes())

    def test_metrics(self):
        # Verify position and percentile conventions directly against ordered samples.
        timings = []
        for i in range(1,5):
            with (DATA/f"screen/{i}-front/timings.csv").open() as f:
                timings.extend(r for r in csv.DictReader(f) if r["mode"] == "lite")
        values = sorted(1000*float(r["seconds"]) for r in timings)
        with (DATA/"jitter.csv").open() as f:
            data = next(r for r in csv.DictReader(f) if r["mode"] == "lite" and r["layout"] == "front")
        # Inclusive P90 is the linear interpolation at rank .9*(32-1) = 27.9.
        self.assertAlmostEqual(float(data["p90_ms"]), .1*values[27]+.9*values[28], places=6)
        for p in range(1,5):
            position = [1000*float(r["seconds"]) for r in timings if int(r["position"]) == p]
            self.assertEqual(len(position), 8)
            self.assertAlmostEqual(float(data[f"pos{p}_ms"]), median(position), places=6)

    def test_load(self):
        groups = [[i, i+100] for i in range(16)]
        row = ["front", "0|1|2|3|4|5|6|7", "A", 2048, 2048, 96, 4, 2, 1,
               .05, .25, .1, .04, 0, 100, 8]
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)/"test"
            folder.mkdir()
            topology = folder.parent/"topology.json"
            topology.write_text(json.dumps(groups))

            def check(table, jobs=None):
                save(folder/"load.csv", LOAD, table)
                return report.check_load(folder, "front", screen_jobs(0) if jobs is None else jobs)

            self.assertEqual(check([row])[0]["duration"], 8)
            for field, value in [("layout","spread"), ("cpus","1|0|2|3|4|5|6|7"),
                                 ("batch","B"), ("steps",95), ("attempts",61),
                                 ("pre_busy",.051), ("pre_max",.26), ("pre_busy",.001),
                                 ("other_busy",1.1), ("cpu_stall",float("nan")),
                                 ("swap_pages",-1), ("duration",0)]:
                with self.subTest(field=field), self.assertRaises(ValueError):
                    bad = row.copy()
                    bad[LOAD.index(field)] = value
                    check([bad])
            with self.assertRaises(ValueError):
                check([])
            with self.assertRaises(ValueError):
                check([row, row])
            with self.assertRaises(ValueError):
                check([row, row], screen_jobs(0)*2)
            groups[15] = [0]
            topology.write_text(json.dumps(groups))
            with self.assertRaises(ValueError):
                check([row])


if __name__ == "__main__":
    unittest.main()
