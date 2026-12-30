"""End-to-end checks for local reports, including failures and privacy filters."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import reproduce as runner  # noqa: E402


class ReportChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = tempfile.TemporaryDirectory(prefix="private-name-")
        cls.addClassCleanup(work.cleanup)
        cls.base = Path(work.name)
        cls.output = cls.base / "report"
        cls.first = cls.invoke(BUILD, cls.output)

    @classmethod
    def invoke(cls, build, output):
        return subprocess.run([sys.executable, "-B", ROOT / "scripts/reproduce.py",
                               "--build", build, "--output", output],
                              cwd=cls.base, capture_output=True, text=True, timeout=630)

    def test_both_cases(self):
        self.assertEqual(self.first.returncode, 0, self.first.stdout + self.first.stderr)
        report = (self.output / "report.md").read_text(encoding="utf-8")
        for token in ("PASS", "Composite,", "h = 250 ", "h = 2500 ", "CMake", "Source revision"):
            self.assertIn(token, report)
        for token in (str(self.base), str(ROOT), str(BUILD), "private-name-", "FAIL"):
            self.assertNotIn(token, report)
        self.assertLess(len(report), 1000)

    def test_no_overwrite(self):
        path = self.output / "report.md"
        original = path.read_bytes()
        self.assertNotEqual(self.invoke(BUILD, self.output).returncode, 0)
        self.assertEqual(path.read_bytes(), original)

    def test_missing_solver(self):
        output = self.base / "missing"
        self.assertEqual(self.invoke(self.base, output).returncode, 1)
        report = (output / "report.md").read_text(encoding="utf-8")
        self.assertIn("FAIL while locating heat2d_material", report)
        self.assertNotIn("PASS", report)

    def test_bad_solver_output(self):
        build, output = self.base / "fake", self.base / "bad"
        build.mkdir()
        solver = build / "heat2d_material"
        solver.write_text("#!/bin/sh\necho 'private-message'\necho 'private-message' >&2\n")
        solver.chmod(0o700)
        result = self.invoke(build, output)
        report = (output / "report.md").read_text(encoding="utf-8")
        self.assertEqual(result.returncode, 1)
        self.assertIn("FAIL while running composite", report)
        self.assertNotIn("private-message", report + result.stdout + result.stderr)

    def test_archive_and_metadata(self):
        with mock.patch.object(runner, "ROOT", self.base), mock.patch.object(runner, "subprocess") as sub:
            self.assertEqual(runner.revision(), "unknown")
            marker = self.base / "STUDY_REVISION"
            marker.write_text("a"*40 + "\n")
            self.assertEqual(runner.revision(), "a"*40)
            marker.write_text("a"*40 + "\nunknown private text")
            self.assertEqual(runner.revision(), "unknown")
            sub.check_output.assert_not_called()
        (self.base / "CMakeCache.txt").write_text(
            "CMAKE_BUILD_TYPE:STRING=Release/private-name\nCMAKE_CACHE_MAJOR_VERSION:INTERNAL=3\n"
            "CMAKE_CACHE_MINOR_VERSION:INTERNAL=28\nCMAKE_CACHE_PATCH_VERSION:INTERNAL=3\n")
        directory = self.base / "CMakeFiles/3.28.3"
        directory.mkdir(parents=True)
        (directory / "CMakeCXXCompiler.cmake").write_text(
            'set(CMAKE_CXX_COMPILER_ID "GNU-private-name")\n'
            'set(CMAKE_CXX_COMPILER_VERSION "13.3.0/private-name")\n')
        self.assertEqual(runner.toolchain(self.base), "CMake 3.28.3, C++ unknown, build type unknown")

    def test_corrupted_summaries(self):
        temp = self.base / "edited"
        (temp / "cooling").mkdir(parents=True)
        for name, summarize in (("composite.csv", runner.composite),
                                ("cooling/summary.csv", runner.cooling)):
            with (self.output / name).open(newline="") as f:
                rows = list(csv.reader(f))
            for column, token in (("residual_J", "nan"), ("stored_J", "inf"),
                                  ("residual_J", "9.94e-13"),
                                  ("stored_J", "0"), ("max_error_K", "1e-3"),
                                  (rows[0][-1], "0.33"), ("source_J", "private-name")):
                edited = rows[-1].copy()
                edited[rows[0].index(column)] = token
                with (temp / name).open("w", newline="") as f:
                    csv.writer(f).writerows(rows[:-1] + [edited])
                with self.subTest(name=name, column=column, token=token), self.assertRaises(ValueError):
                    summarize(temp)
            with (temp / name).open("w", newline="") as f:
                csv.writer(f).writerows(rows[:-1])
            with self.assertRaises(ValueError):
                summarize(temp)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    BUILD = parser.parse_args().build.resolve()
    unittest.main(argv=[sys.argv[0]])
