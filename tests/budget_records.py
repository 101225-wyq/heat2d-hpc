"""Check saved trials and synthetic counterexamples without requiring MPI."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import budget_report as report
import budget_confirm as confirm
import budget_local as local
from balance_report import save
from selection_run import TIME, TRACE


def decision(trial, epoch, rank, length, choice, probe):
    # A tie keeps the fixed incumbent. All times are seconds.
    if probe:
        values = (12, choice, 0, .00001, .001, .001, *([0]*5), *([.001]*4),
                  1, .00002 if trial[0] == "diagnose" else 0)
    else:
        values = (0, choice, *([0]*15))
    return [*trial, epoch, rank, length, *values]


def records():
    # One small 128-step job. V2 and the uniform cap probe, V3 skips.
    jobs, times, traces = [], [], []
    for phase, rounds in (("time", 8), ("diagnose", 4)):
        job = (phase, "A", 31, 64, 128, 2, 2)
        jobs.append(job)
        for rep in range(1, rounds+1):
            for pos, offset in enumerate((0, 1, 3, 2), 1):
                idx = (offset+rep) % 4
                trial = (*job, rep, pos, ("combined", "v2", "steps", "adaptive")[idx])
                times.append([*trial, (.03, .04, .03, .02)[idx], 0, 0])
                if idx:
                    traces.extend(decision(trial, 1, rank, 128, 4, idx != 3) for rank in (0, 1))
    return jobs, times, traces


class BudgetRecords(unittest.TestCase):
    def test_archive(self):
        data = Path(__file__).resolve().parents[1]/"evidence/hybrid-budget"
        summary, effects, costs = report.summarize(data)
        self.assertEqual((len(summary), len(effects), len(costs)), (32, 192, 96))
        for mode, expected in [("v2", 272), ("steps", 192), ("adaptive", 128)]:
            self.assertEqual(sum(c[9] for c in costs if c[6] == mode), expected)
        local_results = local.summarize(data/"local")
        self.assertEqual(len(local_results), 18)
        self.assertTrue(all(row[6] == 32 for row in local_results))
        confirmation = confirm.summarize(data/"confirm")
        self.assertEqual(len(confirmation), 27)
        self.assertTrue(all(row[6] == 64 for row in confirmation))
        with tempfile.TemporaryDirectory() as folder:
            for name, header, rows in [("summary", report.SUMMARY, summary),
                                       ("effects", report.EFFECTS, effects),
                                       ("costs", report.COSTS, costs),
                                       ("local", confirm.HEADER, local_results),
                                       ("confirmation", confirm.HEADER, confirmation)]:
                file = name+".csv"
                save(Path(folder)/file, header, rows)
                self.assertEqual((Path(folder)/file).read_bytes(), (data/file).read_bytes())

    def test_local(self):
        trial = ("time", "B", 2048, 2048, 96, 4, 2, 1, 1, "lite")
        rows = [decision(trial, 1, rank, 96, 2, False) for rank in range(4)]
        for row in rows:
            row[TRACE.index("prefix")] = 4
            for field in ("mpi", "primary", "worker"):
                row[TRACE.index(field)] = .00001 if field == "mpi" else .001
        def replay():
            return local.check_local(iter(list(map(str, r)) for r in rows), trial, 1)
        self.assertEqual(replay()[:4], (1, 4, 0, 2))
        for field in ("shift", "reductions", "a1"):
            rows[-1][TRACE.index(field)] = 1
            with self.assertRaises(ValueError):
                replay()
            rows[-1][TRACE.index(field)] = 0

    def test_thresholds(self):
        # 1024 columns with two ranks and two threads. One extra row affects
        # rank 0 only but changes the decision on both ranks.
        for ny, minimum in [(256, 192), (257, 120), (1024, 120), (1025, 192)]:
            for steps, windows in [(minimum-1, []), (minimum, [minimum]),
                                   (511+minimum, [511+minimum]), (512+minimum, [512, minimum])]:
                with self.subTest(ny=ny, steps=steps):
                    trial = ("time", "A", 1022, ny, steps, 2, 2, 1, 1, "adaptive")
                    rows = [list(map(str, decision(trial, i, r, n, 4, bool(windows))))
                            for i, n in enumerate(windows or [steps], 1) for r in (0, 1)]
                    stats = report.check_budget(iter(rows), trial, 1)
                    self.assertEqual(stats[0], len(windows))
                    self.assertEqual(stats[6], steps-12*len(windows))
                    rows[0][TRACE.index("length")] = str(steps-1)
                    with self.assertRaises(ValueError):
                        report.check_budget(iter(rows), trial, 1)

    def test_confirmation(self):
        self.assertFalse(report.direct_combined(("A", 31, 15, 63, 2, 2)))
        self.assertFalse(report.direct_combined(("A", 31, 32, 63, 1, 2)))
        self.assertFalse(report.direct_combined(("A", 31, 32, 63, 2, 1)))
        self.assertFalse(report.direct_combined(("A", 31, 32, 0, 2, 2)))
        job = (31, 32, 128, 2, 2)
        self.assertTrue(report.direct_combined(("A", *job)))
        runs = {(b, *job): {"v2": [4]*8, "combined": [2]*8, "steps": [1]*8,
                              "adaptive": [2]*8} for b in ("A", "B")}
        with patch.object(confirm, "SHORT", [job]), patch.object(confirm, "read_campaign",
                                                                 return_value=(runs, {})):
            rows = confirm.summarize(Path("."))
        self.assertEqual(rows[0][5:], ("combined", 64, 0, 0, 0, 0, 0, 0))
        self.assertEqual(rows[1][5:], ("v2", 64, 64, 8, .5, .5, .5, .5))
        self.assertEqual(rows[2][5:], ("steps", 64, 0, 0, -1, -1, -1, -1))

    def test_baseline(self):
        for mode, ny, steps in [("v2", 16, 63), ("steps", 15, 119), ("adaptive", 15, 704)]:
            trial = ("time", "A", 31, ny, steps, 2, 2, 1, 1, mode)
            rows = [list(map(str, decision(trial, 1, r, steps, 0, False))) for r in (0, 1)]
            self.assertEqual(report.check_budget(iter(rows), trial, 1), (0, 0, 0, 1, 0, 0, 0, 0))

    def replay(self, jobs, times, traces):
        with tempfile.TemporaryDirectory() as tmp, patch.object(report, "schedule", return_value=jobs):
            folder = Path(tmp)
            save(folder/"timings.csv", TIME, times)
            save(folder/"decisions.csv", TRACE, traces)
            return report.summarize(folder)

    def test_costs(self):
        summary, effects, costs = self.replay(*records())
        info = report.describe(summary, effects, costs)
        self.assertIn("extra skips vs uniform   groups=1", info)
        self.assertIn("median time saving=+50.00%", info)
        self.assertEqual(summary[0][6:], (30, 40, 30, 20, 8448, 192))
        self.assertIn(("v2", "adaptive", 2, 2, 2, 2, 8), [r[6:] for r in effects])
        self.assertEqual(costs[0][7:], (8, 96, 8, 48, 0, 0, 928, 20))
        self.assertEqual(costs[1][7:], costs[0][7:])
        self.assertEqual(costs[2][7:], (0, 0, 0, 8, 0, 0, 1024, 0))

    def test_reject(self):
        for field, bad in [("missing", None), ("duplicate", None), ("position", 2),
                           ("previous_diff", 1e-10), ("current_diff", float("nan")),
                           ("choice", 0), ("prefix", 12), ("reductions", 1),
                           ("reduction_s", .001), ("shift", 1), ("mpi", .001)]:
            with self.subTest(field=field):
                jobs, times, traces = records()
                if field == "missing":
                    traces.pop()
                elif field == "duplicate":
                    traces.append(traces[-1])
                elif field in TIME:
                    times[0][TIME.index(field)] = bad
                else:
                    row = next(r for r in traces if r[TRACE.index("mode")] == "adaptive")
                    row[TRACE.index(field)] = bad
                with self.assertRaises(ValueError):
                    self.replay(jobs, times, traces)


if __name__ == "__main__":
    unittest.main()
