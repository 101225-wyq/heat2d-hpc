#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

struct Case {
    int nx, ny;
    std::vector<int> calls;
    bool budget_only = false;
};

void check_decisions(const std::vector<AdaptiveDecision>& trace, std::size_t first,
                     int steps, bool layout, int minimum, int owned, Schedule mode)
{
    // Expected windows depend only on global input, never the local trace size.
    const bool fallback = !layout || steps < minimum;
    const bool fixed = layout && steps > 0 && fallback && minimum > 64;
    int remaining = steps, incumbent = 4, retained = 0;
    do {
        if (first >= trace.size())
            throw std::runtime_error("missing adaptive decision");
        const auto& d = trace[first++];
        const int window = !fallback && remaining >= 512+minimum ? 512 : remaining;
        if (d.steps != window || d.choice < 0 || d.choice > (mode==Schedule::adaptive_v1 ? 3 : 4) ||
            d.shift < 0 || d.shift > std::max(0, owned-2))
            throw std::runtime_error("invalid adaptive decision");
        if (fallback ? (d.prefix || d.choice != (fixed ? 4 : 0) || d.reductions ||
                        d.reduction_time || d.mpi || d.primary || d.worker || d.shift)
                     : (d.prefix <= 0 || d.prefix > window))
            throw std::runtime_error("wrong adaptive prefix or fallback");
        if (!fallback && (mode == Schedule::adaptive_v2 || minimum > 64)) {
            if (window < minimum || (minimum > 64 && d.prefix*(minimum/12) > window))
                throw std::runtime_error("trial fraction exceeds budget");
            if (d.reductions != 1 || d.prefix != (incumbent == 4 ? 12 : 8) ||
                (incumbent != 4 && d.shift != retained) ||
                (d.choice != 4 && d.choice != 2 && d.choice != 3))
                throw std::runtime_error("invalid adaptive retention or window budget");
            incumbent = d.choice;
            retained = d.shift;
        }
        if (!fallback && mode == Schedule::expanded && d.scores[4] <= 0)
            throw std::runtime_error("missing combined control");
        // Each rank may choose a different shift for its own row assignment.
        int root[] = {d.steps, d.prefix, d.choice};
        MPI_Bcast(root, 3, MPI_INT, 0, MPI_COMM_WORLD);
        if (d.steps != root[0] || d.prefix != root[1] || d.choice != root[2])
            throw std::runtime_error("inconsistent decisions across ranks");
        remaining -= window;
    } while (remaining > 0);
    if (first != trace.size())
        throw std::runtime_error("extra adaptive decisions");
}

void check_layers(World w, const Partition& part, Field& f, Field& ref, Field& result,
                  double& worst)
{
    for (int layer = 0; layer < 2; ++layer) {
        gather(w, part, f, &result);
        if (!w.rank) {
            const double diff = max_difference(result, ref);
            if (diff > 1e-12)
                throw std::runtime_error("adaptive field differs from serial");
            worst = std::max(worst, diff);
        }
        f.swap_buffers();
        ref.swap_buffers();
    }
}

void check_stats(const std::vector<HybridTimes>& stats, int owned, int count, bool fixed)
{
    if (fixed) {
        const int team = static_cast<int>(stats.size());
        const int share = (owned+team-1)/team;
        const int primary = share-share/16;
        for (int i = 0; i < team; ++i) {
            const int n = i == 0 ? primary : (owned-primary)/(team-1) + (i <= (owned-primary)%(team-1));
            if (stats[i].rows != static_cast<long long>(n)*count)
                throw std::runtime_error("short solve did not use the fixed row split");
        }
    }
    long long rows = 0;
    for (const auto& t : stats) {
        for (double seconds : {t.exchange, t.ready, t.compute, t.finish})
            if (!std::isfinite(seconds) || seconds < 0)
                throw std::runtime_error("invalid adaptive timer");
        if (t.rows < 0 || t.rows > static_cast<long long>(owned)*count)
            throw std::runtime_error("invalid thread row count");
        rows += t.rows;
    }
    if (rows != static_cast<long long>(owned)*count)
        throw std::runtime_error("row total lost or duplicated at a window boundary");
}
}

int main(int argc, char** argv)
{
    if (!init_funneled(&argc, &argv))
        return 1;
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &w.size);
    try {
        if (argc != 2)
            throw std::invalid_argument("expected thread count");
        const int team = parse<int>(argv[1]);
        if (team < 1 || team > 1024)
            throw std::invalid_argument("invalid thread count");
        const int limit = 4*team*w.size;
        // At limit-1, only the last rank is short of the minimum.
        std::vector<Case> tests{
            {1, w.size, {0, 1, 2, 65}},
            {13, 2*w.size+1, {67}},
            {31, limit-1, {64}},
            {31, limit, {63, 64, 65}},
            {257, limit+1, {65, 0, 67}},
            {43, limit+1, {575}},
            {43, limit+1, {576}},
            {43, limit+1, {577, 1}},
            {19, limit+1, {1089}},
            {33, 17*team*w.size+1, {0, 1, 63, 64, 119, 120, 191, 192, 193}, true},
            {17, limit, {631, 632, 703, 704}, true},
            {23, limit-1, {193}, true}
        };

        // 2048 doubles per row and 32 rows per thread give exactly 1 MiB
        // across two buffers. Only rank 0 owns the extra row, so a local
        // working-set test would cause different collective call counts.
        if (w.size == 3 && team == 2) {
            tests.push_back({2046, 32*team*w.size+1, {193}});
            tests.push_back({2046, 32*team*w.size+1, {119, 120, 121}, true});
            tests.push_back({4094, 64*team*w.size+1, {121}, true});
        }

        double worst = 0;
        int checks = 0;
        for (const auto& test : tests) {
            const int cols = test.nx+2;
            const Partition part(w, cols, test.ny);
            const auto rate = experiment_rate(test.nx, test.ny);
            const auto bytes = 16LL * cols * ((test.ny + w.size*team - 1)/(w.size*team));
            const bool middle = bytes > 1048576 && bytes <= 4194304;
            const bool layout = w.size > 1 && team > 1 && test.ny >= limit;
            for (auto mode : {Schedule::adaptive_v1, Schedule::expanded, Schedule::adaptive_v2,
                              Schedule::step_budget, Schedule::adaptive_v3})
            for (bool profile : {false, true}) {
                const int minimum = mode == Schedule::adaptive_v3 ? (middle ? 120 : 192)
                                    : mode == Schedule::step_budget ? 120 : 64;
                if (test.budget_only && minimum == 64) continue;
                Field ref = experiment_field(test.nx, test.ny);
                ref.set_inside(test.nx, part.counts.front()/cols, -0.75);
                Field f(cols, part.owned+2), result(cols, test.ny+2);
                scatter(w, part, &ref, f);
                Hybrid plan{team, mode};
                std::vector<AdaptiveDecision> trace;
                plan.trace = &trace;
                for (int count : test.calls) {
                    const auto first = trace.size();
                    const auto* current = f.current();
                    const auto* next = f.next();
                    if (profile) {
                        std::vector<HybridTimes> stats(team);
                        advance_partition<true>(f, part, rate, count, plan, stats.data());
                        check_stats(stats, part.owned, count,
                                    layout && count > 0 && count < minimum && minimum > 64);
                    } else {
                        advance_partition(f, part, rate, count, plan);
                    }
                    check_decisions(trace, first, count, layout, minimum, part.owned, mode);
                    if (f.current() != (count%2 ? next : current) ||
                        f.next() != (count%2 ? current : next))
                        throw std::runtime_error("wrong buffer after adaptive advance");

                    // Reuse the state for the next call, including a zero-step restart.
                    advance(ref, rate, count);
                    check_layers(w, part, f, ref, result, worst);
                    ++checks;
                }
            }
        }
        // Only the first rank's average share rounds up past 4 MiB.
        // Check the four-step alternative both with and without accounting.
        if (w.size == 2 && team == 4) {
            constexpr int nx = 8190, ny = 257, count = 65;
            const Partition part(w, nx+2, ny);
            const auto rate = experiment_rate(nx, ny);
            Field ref = experiment_field(nx, ny);
            Field start(nx+2, part.owned+2), result(nx+2, ny+2);
            scatter(w, part, &ref, start);
            advance(ref, rate, count);
            for (bool profile : {false, true}) {
                Field f = start;
                std::vector<AdaptiveDecision> trace;
                Hybrid plan{team, Schedule::adaptive, &trace};
                if (profile) {
                    std::vector<HybridTimes> stats(team);
                    advance_partition<true>(f, part, rate, count, plan, stats.data());
                    check_stats(stats, part.owned, count, false);
                } else {
                    advance_partition(f, part, rate, count, plan);
                }
                if (trace.size() != 1 || trace[0].prefix != 4 || trace[0].steps != count ||
                    trace[0].choice != 2 || trace[0].reductions || trace[0].shift < 0 ||
                    trace[0].shift > (part.owned+team-1)/team/8)
                    throw std::runtime_error("invalid four-step local probe");
                check_layers(w, part, f, ref, result, worst);
                ++checks;
            }
        }
        if (!w.rank)
            std::cout << "ranks=" << w.size << " threads=" << team
                      << " checks=" << checks << " max_abs_diff=" << worst << '\n';
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
