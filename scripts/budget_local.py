"""Test the four-step local-only proposal on large, short workloads."""
from adaptive_report import read, transfer
from budget_confirm import compare_blocks, run_comparison
from budget_report import budget, check_budget, direct_combined
from selection_run import TRACE, ordered_jobs

BLOCKS = ("pair1", "pair2")
MODES = ("combined", "v2", "adaptive", "lite")
# Three previously measured jobs and three fresh shapes, all over 4 MiB.
JOBS = [(2048, 2048, 96, 4, 2), (1571, 1453, 96, 4, 2), (1537, 1441, 128, 4, 2),
        (1729, 1601, 80, 4, 2), (1811, 1381, 113, 2, 4), (1789, 1617, 168, 3, 2)]


def schedule():
    return (job for job in ordered_jobs(JOBS) if job[0] == "time")


def check_local(reader, trial, seconds):
    if trial[-1] != "lite":
        return check_budget(reader, trial, seconds)
    key = trial[1:7]
    _, _, ny, steps, ranks, team = key
    if not direct_combined(key) or steps < 64 or budget(key)[0] <= 4*2**20:
        raise ValueError("expected a short solve with a large slab")
    for rank in range(ranks):
        row = read(reader, (*trial, 1, rank, steps, 4, 2), len(TRACE))
        shift, mpi, primary, worker = row[:4]
        n = ny//ranks + (rank < ny % ranks)
        expected = min(transfer(n, team, mpi, primary, worker), ((n+team-1)//team)//8)
        if shift != expected or min(mpi, primary, worker) <= 0 or any(row[4:]):
            raise ValueError("invalid local-only probe or extra collective")
    return (1, 4, 0, 2, 0, 0, 0, 0.0)


def summarize(directory):
    return compare_blocks(directory, BLOCKS, JOBS, schedule, MODES, check_local)


if __name__ == "__main__":
    run_comparison(BLOCKS, schedule, "local-", summarize, "Local")
