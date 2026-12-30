"""Regenerate saved statistics and reject damaged trial or phase information."""
import contextlib
import csv
import io
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import tail_report as tr
import tail_snapshot as snap

DATA = Path(__file__).resolve().parents[1]/"evidence/hybrid-tail"


class TailRecords(unittest.TestCase):
    def test_archive(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            out = Path(tmp)
            tr.report(DATA, out)
            self.assertEqual(len(list(out.glob("*.csv"))), 11)
            for path in out.glob("*.csv"):
                self.assertEqual(path.read_bytes(), (DATA/path.name).read_bytes(), path.name)

    def test_snapshot(self):
        for name in ("snapshot", "snapshot-front", "snapshot-back"):
            with contextlib.redirect_stdout(io.StringIO()) as stream:
                snap.report(DATA/name)
            self.assertEqual(stream.getvalue(), (DATA/name/"summary.csv").read_text())

    def test_corruption(self):
        for phase, filename, column, value in (
            ("diagnose", "metrics", "blocks", "100"),
            ("diagnose", "metrics", "worker_edge_wait", "10"),
            ("diagnose", "metrics", "max_wait", "999"),
            ("time", "metrics", "primary_bulk_wait", "0.1"),
            ("time", "timings", "previous_diff", "nan"),
            ("time", "timings", "current_diff", "1e-6"),
            ("time", "timings", "position", "4"),
            ("time", "decisions", "shift", "999"),
        ):
            name, jobs = next((n,j) for n,j in tr.batches(front=True) if n.startswith(phase))
            with tempfile.TemporaryDirectory() as tmp, self.subTest(column=column):
                folder = Path(tmp)/name
                shutil.copytree(DATA/"front"/name, folder)
                path = folder/(filename+".csv")
                with path.open(newline="") as f:
                    rows = list(csv.reader(f))
                rows[1][rows[0].index(column)] = value
                with path.open("w", newline="") as f:
                    csv.writer(f).writerows(rows)
                with self.assertRaises(ValueError):
                    tr.block(folder, jobs, tr.FRONT_MODES)


if __name__ == "__main__":
    unittest.main()
