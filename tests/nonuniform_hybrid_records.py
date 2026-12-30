"""Offline regression of the four-core nonuniform campaign. No solver launches."""
import csv
from itertools import permutations, product
import math
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import nonuniform_hybrid_report as report
import nonuniform_single as single
from nonuniform_hybrid_check import CASES as WALLS, TEAMS
from nonuniform_hybrid_run import idle_window, plan

DATA = ROOT/"evidence"/"nonuniform-hybrid"


def records(name):
    with (DATA/f"{name}.csv").open(newline="") as f:
        return list(csv.DictReader(f, strict=True))


def launches():
    for batch, block, order, sizes in plan():
        for slot, case in enumerate(order, 1):
            yield [str(batch), str(block), str(slot), case], sizes


class HybridRecords(unittest.TestCase):
    def test_schedule(self):
        self.assertEqual(len(report.read(DATA/"samples.csv")), 864)
        for batch in (1, 2):
            orders = [order for b, _, order, _ in plan() if batch == b]
            self.assertEqual(len(orders), 6)
            for launch in [*orders, *zip(*orders, strict=True)]:
                self.assertCountEqual(launch, report.CASES)
            self.assertCountEqual([pair for row in orders for pair in zip(row, row[1:])],
                                  permutations(report.CASES, 2))
        with (DATA/"samples.csv").open(newline="") as f:
            rows = csv.reader(f)
            self.assertEqual(next(rows), report.FIELDS)
            for key, sizes in launches():
                self.assertEqual(sizes, report.SIZES if (int(key[0])+int(key[1]))%2
                                 else report.SIZES[::-1])
                for n in sizes:
                    for trial, probe in (("1", "0"), ("2", "0"), ("3", "0"), ("1", "1")):
                        self.assertEqual(next(rows)[:8], [*key[:3], trial, probe, key[3], str(n), "96"])
            self.assertIsNone(next(rows, None))

    def test_load(self):
        with (DATA/"load.csv").open(newline="") as f:
            rows = csv.reader(f, strict=True)
            self.assertEqual(next(rows), "batch block slot backend attempt mean_busy peak_busy".split())
            for row, (key, _) in zip(rows, launches(), strict=True):
                self.assertEqual(row[:4], key)
                attempt, avg, peak = map(float, row[4:])
                self.assertTrue(attempt.is_integer() and 1 <= attempt <= 30)
                self.assertTrue(0 <= avg <= .05 and avg <= peak <= min(.25, 4*avg+1e-14))

    def test_idle_window(self):
        cpus = [0, 2, 4, 6]
        start = dict.fromkeys(cpus, (0, 0))
        busy = dict.fromkeys(cpus, (100, 94))
        idle = dict.fromkeys(cpus, (100, 96))
        with patch("mixed_parallel_run.time.sleep"), patch("mixed_parallel_run.activity") as ticks:
            ticks.side_effect = [start, busy, start, idle]
            attempt, avg, peak = idle_window(cpus)
            self.assertEqual(attempt, 2)
            self.assertAlmostEqual(avg, .04)
            self.assertAlmostEqual(peak, .04)
            ticks.side_effect = [start, busy]*30
            with self.assertRaises(RuntimeError):
                idle_window(cpus)

    def test_build_pair(self):
        # The two builds must differ only in the per-step single-thread switch.
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for mode in ("OFF", "ON"):
                (root/mode).mkdir()
                (root/mode/"CMakeCache.txt").write_text(
                    "CMAKE_BUILD_TYPE:STRING=Release\nHEAT2D_NONUNIFORM_PACKED:BOOL=ON\n"
                    "HEAT2D_NONUNIFORM_BATCH:BOOL=OFF\n"
                    f"HEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS:BOOL={mode}\n")
            with patch("nonuniform_hybrid_run.os.sched_getaffinity", return_value={0, 2, 4, 6}), \
                    patch.object(Path, "read_text", autospec=True, side_effect=self.read_config):
                for mode in ("OFF", "ON"):
                    single.configuration(root/mode, [0, 2, 4, 6], mode == "ON")
                    with self.assertRaises(ValueError):
                        single.configuration(root/mode, [0, 2, 4, 6], mode != "ON")

    @staticmethod
    def read_config(path):
        return path.read_bytes().decode() if path.name == "CMakeCache.txt" else str(path)

    def test_invalid_samples(self):
        with (DATA/"samples.csv").open(newline="") as f:
            header, *rows = csv.reader(f)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"samples.csv"

            def reject(values):
                with path.open("w", newline="") as f:
                    csv.writer(f).writerows([header, *values])
                with self.assertRaises(ValueError):
                    report.read(path)

            reject(rows[:-1])
            reject([*rows, rows[0]])
            for case, field, value in ((None, "seconds", "nan"), (None, "seconds", "0"),
                                       (None, "current", "2e-12"), (None, "previous", "inf"),
                                       (None, "setup", "1"), (None, "steps", "95"),
                                       ("h14", "halo", ".00001"), ("h22", "team_wait", "0"),
                                       ("h41", "team_compute", "1e-20"), ("mpi", "reduce", "0"),
                                       ("omp", "barrier", "0"), ("serial", "compute", "100")):
                with self.subTest(case=case, field=field):
                    i = next(i for i, r in enumerate(rows) if not case or r[4:6] == ["1", case])
                    bad = rows[i].copy()
                    bad[header.index(field)] = value
                    reject([*rows[:i], bad, *rows[i+1:]])
            # Cyclic Latin square preserves all slot counts but breaks carryover balance.
            for row in rows:
                row[2] = str(1 + (report.CASES.index(row[5])+int(row[1]))%6)
            reject(rows)

    def test_consistency_and_heat(self):
        for (p, t), r in zip(TEAMS, records("consistency"), strict=True):
            self.assertEqual((int(r["ranks"]), int(r["threads"]), int(r["pairs"])), (p, t, 1810))
            for key in ("max_current", "max_previous"):
                self.assertTrue(0 <= float(r[key]) <= 1e-12)
        for name, prefix in (("balance", "max_"), ("heat", "")):
            cases = (product(TEAMS, WALLS) if prefix else
                     product([team for team in TEAMS if math.prod(team) == 4], report.SIZES))
            for ((p, t), case), r in zip(cases, records(name), strict=True):
                self.assertEqual((int(r["ranks"]), int(r["threads"])), (p, t))
                if prefix:
                    self.assertEqual((r["case"], int(r["steps"])), (case, 200))
                else:
                    self.assertEqual(int(r["n"]), case)
                    self.assertTrue(0 < float(r["dt"]) < math.inf)
                    self.assertEqual(int(r["sendrecv"]), 192 if p > 1 else 0)
                    self.assertEqual(int(r["guards"]), 96 if p > 1 else 0)
                    for key in ("current", "previous"):
                        self.assertTrue(0 <= float(r[key]) <= 1e-12)
                heat = float(r["abs_cut_heat"])
                self.assertTrue(0 < heat < math.inf if p > 1 else heat == 0)
                for key in ("node", "slab", "step", "cumulative"):
                    self.assertTrue(0 <= float(r[prefix+key]) < (1e-11 if key == "cumulative" else 1e-12))

    def test_convergence(self):
        data = records("convergence")
        self.assertEqual([int(r["N"]) for r in data], [16, 32, 64, 128])
        for prev, row in zip(data, data[1:]):
            for label in ("max", "l2"):
                key = label+"_error"
                order = math.log2(float(prev[key])/float(row[key]))
                self.assertAlmostEqual(order, float(row["order_"+label]))
                if int(row["N"]) >= 64:
                    self.assertTrue(1.9 < order < 2.1)

    def test_statistics(self):
        times = {0: [6, 2, 4], 1: [3, 1, 5]}
        self.assertEqual(report.stats(times, [0, 1]), (3.5, 5.5))
        groups = dict.fromkeys(report.CASES, times)
        groups["h22"] = {i: [t/2 for t in values] for i, values in times.items()}
        gains = list(report.estimates(groups, [0, 1]))
        for pair, saved in ((("omp", "h22"), 50), (("h22", "h41"), -100)):
            k = 2*report.PAIRS.index(pair)
            self.assertEqual(gains[k:k+2], [saved, saved])

    def test_single_thread_ablation(self):
        source = DATA/"single"
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            runs = out/"runs.csv"
            shutil.copyfile(source/"runs.csv", runs)
            single.replay(out)
            self.assertEqual((out/"comparison.csv").read_bytes(), (source/"comparison.csv").read_bytes())
            with runs.open(newline="") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 432)
            after = next(r for r in rows if r["variant"] == "after" and r["profile"] == "1")
            after["barrier"] = after["team_wait"] = "1e-8"
            with runs.open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=single.HEADER)
                writer.writeheader()
                writer.writerows(rows)
            with self.assertRaises(ValueError):
                single.read(runs)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            shutil.copyfile(DATA/"samples.csv", directory/"samples.csv")
            report.report(directory)
            for name in ("summary.csv", "effects.csv", "phases.csv"):
                with self.subTest(name=name):
                    self.assertEqual((directory/name).read_bytes(), (DATA/name).read_bytes())


if __name__ == "__main__":
    unittest.main()
