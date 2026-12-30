"""Check experiment bookkeeping in a temporary, deliberately corrupted export."""
import csv
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from roof_report import report
from simd_counters import summarize as summarize_counts


class Records(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)
        for sub in (".", "confirm", "cal"):
            folder = self.directory / sub
            folder.mkdir(exist_ok=True)
            for file in ("environment.txt", "timings.csv"):
                shutil.copyfile(ROOT / "evidence/simd" / sub / file, folder / file)

    def test_summary(self):
        report(self.directory)
        for folder, expected in ((".", 60), ("confirm", 18)):
            with (self.directory / folder / "summary.csv").open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), expected)
            for r in rows:
                if r["variant"] == "baseline":
                    self.assertEqual(float(r["speedup"]), 1)
                if "blocked" in r["variant"]:
                    self.assertEqual(r["model_gflops"], "")
                else:
                    self.assertAlmostEqual(float(r["model_gflops"]),
                                           min(float(r["compute_gflops"]), float(r["stream_gbs"])*9/16))

    def test_hardware_events(self):
        source = ROOT / "evidence/simd/counters"
        path = self.directory / "events.csv"
        shutil.copyfile(source / "events.csv", path)
        summarize_counts(self.directory)
        self.assertEqual((source / "summary.csv").read_text(),
                         (self.directory / "summary.csv").read_text())
        with path.open() as f:
            rows = list(csv.DictReader(f))
        rows[0]["running_ns"] = "0"
        with path.open("w") as f:
            writer = csv.DictWriter(f, rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        with self.assertRaises(ValueError):
            summarize_counts(self.directory)

    def test_invalid(self):
        for sub, field, bad in ((".", "seconds", "nan"), ("confirm", "seconds", "0"),
                                ("confirm", "position", "0"), (".", "max_abs_diff", "1e-6"),
                                ("cal", "work", "-1"), ("cal", "rate", "1e8"),
                                ("cal", "passes", "0"), (".", "repeat", "1"),
                                (".", "missing", None), ("confirm", "duplicate", None)):
            path = self.directory / sub / "timings.csv"
            raw = path.read_text()
            with self.subTest(field=field, sub=sub):
                reader = csv.DictReader(raw.splitlines())
                rows = list(reader)
                if field == "missing":
                    rows.pop()
                elif field == "duplicate":
                    rows.append(rows[0])
                else:
                    rows[-1][field] = bad
                with path.open("w") as f:
                    writer = csv.DictWriter(f, reader.fieldnames)
                    writer.writeheader()
                    writer.writerows(rows)
                with self.assertRaises(ValueError):
                    report(self.directory)
            path.write_text(raw)


if __name__ == "__main__":
    unittest.main()
