"""Replay both ordering passes and reject misleading fixed-budget comparisons."""
import csv
from pathlib import Path
import sys
from unittest.mock import patch
import tempfile
import unittest

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "scripts"))
from hybrid import measure, summarize

data = root / "evidence" / "hybrid"


class Records(unittest.TestCase):
    @patch.dict("os.environ", OMP_THREAD_LIMIT="1", OMP_NUM_THREADS="99", GOMP_SPINCOUNT="0")
    @patch("hybrid.subprocess.run")
    def test_environment_reaches_launcher(self, launch):
        proc = launch.return_value
        proc.returncode = 0
        proc.stderr = "r0.t0=0\nr0.t1=2\nr1.t0=4\nr1.t1=6\n"
        proc.stdout = "repeat,seconds,max_abs_diff\n" + "".join(f"{i},1,0\n" for i in range(1, 6))
        measure(Path("build"), [0, 2, 4, 6], 13, 5, "hybrid", 2, 2)
        env = launch.call_args.kwargs["env"]
        self.assertEqual(env["OMP_NUM_THREADS"], "2")
        self.assertEqual(env["OMP_PROC_BIND"], "close")
        self.assertEqual(env["OMP_DYNAMIC"], "false")
        self.assertEqual(env["GOMP_SPINCOUNT"], "300000")
        self.assertNotIn("OMP_THREAD_LIMIT", env)
        proc.stderr = proc.stderr.replace("r1.t1=6", "r1.t1=4")
        with self.assertRaises(RuntimeError):
            measure(Path("build"), [0, 2, 4, 6], 13, 5, "hybrid", 2, 2)

    def test_replay(self):
        rows = summarize(data / "raw.csv")
        with (data / "summary.csv").open() as f:
            expected = list(csv.reader(f))[1:]
        self.assertEqual(len(rows), 28)
        self.assertEqual([list(map(str, row)) for row in rows], expected)
        for _, _, _, name, p, t, mid, low, high, _ in rows:
            self.assertEqual(p*t, 1 if name == "serial" else 8)
            self.assertTrue(low <= mid <= high)

    def test_corrupt_data(self):
        with (data / "raw.csv").open() as f:
            original = list(csv.reader(f))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "raw.csv"
            for key, value in (("seconds", "nan"), ("max_abs_diff", "0.1"),
                               ("threads", "8"), ("repeat", "2"),
                               ("missing", ""), ("duplicate", "")):
                with self.subTest(key=key):
                    rows = [row[:] for row in original]
                    if key == "missing":
                        rows.pop()
                    elif key == "duplicate":
                        rows.append(rows[-1])
                    else:
                        rows[1][rows[0].index(key)] = value
                    with path.open("w", newline="") as out:
                        csv.writer(out).writerows(rows)
                    with self.assertRaises(ValueError):
                        summarize(path)


if __name__ == "__main__":
    unittest.main()
