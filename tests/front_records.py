"""Audit archived front timing runs without MPI, PMU access or the original host."""
import contextlib
import csv
import io
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import front_report

DATA = ROOT/"evidence/hybrid-front"


class FrontRecords(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            out = Path(tmp)
            front_report.report(DATA, out)
            for name in ("summary", "batches", "diagnostics", "intervals", "pairs", "ranks", "effects"):
                file = out/(name+".csv")
                self.assertEqual(file.read_bytes(), (DATA/file.name).read_bytes(), name)

    def test_reject(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            source = shutil.copytree(DATA, Path(tmp)/"source")
            out = Path(tmp)/"replay"
            out.mkdir()
            for stage, job, kind, column, value in (
                ("survey", "d1", "interval", 3, "16"),  # first cut should be step 8
                ("survey", "d1", "split", 5, "33"),     # impossible first transfer
                ("capdiag", "1B", "thread", 18, "0"),  # rows
                ("repeat", "1B", "time", -1, "1e-13"),
                ("screen", "p11A", "solve", 2, "nan"),
                ("confirm", "1A", "solve", -1, "2e-12"),
                ("paired", "1A", "time", 2, "2"),       # duplicate position
            ):
                with self.subTest(stage=stage, kind=kind):
                    file = source/stage/"raw"/(job+".csv")
                    original = file.read_bytes()
                    with file.open(newline="") as f:
                        rows = list(csv.reader(f))
                    row = next(r for r in rows if r[0] == kind)
                    self.assertNotEqual(row[column], value)
                    row[column] = value
                    with file.open("w", newline="") as f:
                        csv.writer(f).writerows(rows)
                    try:
                        with self.assertRaises(ValueError):
                            front_report.report(source, out)
                    finally:
                        file.write_bytes(original)


if __name__ == "__main__":
    unittest.main()
