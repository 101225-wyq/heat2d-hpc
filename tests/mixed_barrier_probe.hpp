#pragma once
#include <chrono>

// Separate executable only. Delay the worker before the arrival stamp at
// rank 0, step 24, then after the barrier before the leave stamp at the
// final rank, step 64. Warmups and unmeasured solves have no timeline.
inline void barrier_probe(int first, int owned, int rows, int id, int step, bool after)
{
    if (id!=1) return;
    if (after ? (step!=63 || first+owned!=rows) : (step!=23 || first!=0)) return;
    using namespace std::chrono;
    const auto until=steady_clock::now()+microseconds(150);
    while (steady_clock::now()<until) {}
}
