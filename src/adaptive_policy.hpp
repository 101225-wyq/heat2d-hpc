#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace heat2d::distributed {
// Indices refer to baseline, equal overlap, shifted overlap, shifted alternating, combined.
// Scores are seconds per window on the slowest rank. Zero means not tested.
struct AdaptiveDecision {
    int steps = 0, prefix = 0, choice = 0, shift = 0;
    double mpi = 0, primary = 0, worker = 0;
    std::array<double,5> scores{};
    std::array<double,4> pairs{};
    int reductions = 0;
    double reduction_time = 0;
};

namespace adaptive {
constexpr int min_steps = 64, period = 512, probe = 4;
constexpr int pair_width = 2, windows = 4;
constexpr int max_prefix = probe + windows * pair_width;

inline bool viable(int ranks, int team, int min_rows)
{
    return ranks > 1 && team > 1 && min_rows / team >= 4;
}

// Limit the fraction of useful steps spent probing an incumbent and a
// challenger. Both scan in the same order only in the reverse band.
inline int budget_steps(bool reverse)
{
    return max_prefix * (reverse ? 10 : 16);
}

// Absorb a tail that cannot afford an independent decision.
inline int epoch(int left, int minimum = min_steps)
{
    return left >= period + minimum ? period : left;
}

// Approximate the largest two-layer slab. These limits are experiment
// parameters, not an assertion about any particular machine's cache.
inline std::int64_t slab_bytes(int cols, int max_rows, int team)
{
    return std::int64_t{2} * 8 * cols * (max_rows/team + (max_rows%team != 0));
}

inline bool try_reverse(int cols, int max_rows, int team)
{
    const auto bytes = slab_bytes(cols, max_rows, team);
    return bytes > (1 << 20) && bytes <= (4 << 20);
}

// A short, large slab can still afford four measured steps at 1/16.
inline bool local_probe(int steps, int cols, int max_rows, int team)
{
    return steps >= probe*16 && steps < budget_steps(false) &&
           slab_bytes(cols, max_rows, team) > (4 << 20);
}

// Probe times cover the same four steps. Charge the slowest worker for
// its share of the incoming rows. Do not also charge its barrier time.
inline int transfer(int rows, int team, double mpi, double primary, double worker)
{
    if (team < 2 || rows / team < 4 || !(primary > 0 && worker > 0 && mpi >= 0)
        || !std::isfinite(mpi + primary + worker))
        return 0;
    const int share = (rows + team - 1) / team;
    const int most = (rows - share + team - 2) / (team - 1);
    const double excess = mpi + primary - worker;
    if (excess <= 0.05 * (mpi + primary))
        return 0;
    const double cost = primary/share + worker/most/(team-1);
    return static_cast<int>(std::min(double(share/4), excess/cost) + 0.5);
}

// Shrink an uncertain four-step estimate halfway toward the fixed split.
inline int local_shift(int proposal, int share, bool damp)
{
    const int clipped = std::min(proposal, share/8);
    return damp ? (clipped + share/16 + 1)/2 : clipped;
}

// Leave an untouched row between the widest two interfaces. Use the
// smallest rank and largest allowed primary discount on every rank.
inline int tile_depth(int requested, int min_rows, int team)
{
    const int q = min_rows/team;
    for (int depth : {8, 4})
        if (requested >= depth && q - q/8 - 2 >= 2*(depth-1)+1)
            return depth;
    return 2;
}

// Balance two contiguous strips by comparing costs per row measured
// inside real blocks. Do not charge a late peer's entire wait.
inline int feedback_shift(int rows, int current, double primary, double worker,
                          double exchange, bool allow_reverse, bool relax_cap = false)
{
    const int share = (rows+1)/2;
    // Only relax after the previous window actually reached the normal cap.
    // A new solve starts at zero, so a single spike cannot unlock it.
    const int upper = relax_cap && current>=share/8 ? share/4 : share/8;
    if (rows < 128 || current < -share/4 || current > upper ||
        !(primary > 0 && worker > 0 && exchange >= 0) ||
        !std::isfinite(primary+worker+exchange))
        return current;
    const int first = share-current;
    const double a = primary/first, b = worker/(rows-first);
    const double cost = std::min(exchange,primary/12);
    if (!(a+b > 0)) return current;
    const double target = (b*rows-cost)/(a+b);
    if (!std::isfinite(target)) return current;
    const int lower = allow_reverse ? -share/4 : 0;
    const int shift = share-static_cast<int>(std::clamp(target+0.5,0.,double(rows)));
    const int clipped = std::clamp(shift,lower,upper);
    return std::abs(clipped-current) < share/32 ? current : clipped;
}

// Pair order incumbent, challenger, challenger, incumbent.
inline bool switch_wins(const std::array<double,4>& t)
{
    for (const double x : t)
        if (!std::isfinite(x) || x <= 0) return false;
    return t[1] < 0.95*t[0] && t[2] < 0.95*t[3];
}

inline int choose(const std::array<double,5>& scores)
{
    if (!(scores[0] > 0) || !std::isfinite(scores[0]))
        return 0;
    int winner = 0;
    for (int i = 1; i < 5; ++i)
        if (scores[i] > 0 && scores[i] < scores[winner])
            winner = i;
    return scores[winner] < 0.97*scores[0] ? winner : 0;
}
}
}
