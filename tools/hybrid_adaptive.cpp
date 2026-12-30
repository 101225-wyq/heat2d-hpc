#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "solve_usage.hpp"
#include "heat2d/experiment.hpp"
#include <iomanip>
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

void emit_decisions(World w, int rep, int pos, const std::vector<AdaptiveDecision>& trace,
                    const char* mode)
{
    // All control fields and scores agree across ranks, but the probe times
    // and the resulting proposed row transfers are local. Gather outside timing.
    using Record = std::array<double,18>;
    std::vector<Record> all(w.size);
    int epoch = 0;
    for (const auto& d : trace) {
        const Record row{double(d.steps), double(d.prefix), double(d.choice), double(d.shift),
                         d.mpi, d.primary, d.worker,
                         d.scores[0], d.scores[1], d.scores[2], d.scores[3], d.scores[4],
                         d.pairs[0], d.pairs[1], d.pairs[2], d.pairs[3],
                         double(d.reductions), d.reduction_time};
        MPI_Gather(row.data(), row.size(), MPI_DOUBLE, all.data(), row.size(), MPI_DOUBLE,
                   0, MPI_COMM_WORLD);
        ++epoch;
        if (!w.rank) {
            for (int rank = 0; rank < w.size; ++rank) {
                std::cout << "decision," << rep << ',' << pos << ',';
                if (mode) std::cout << mode << ',';
                std::cout << epoch << ',' << rank;
                const int fields = mode ? 18 : 11;
                for (int k=0; k<fields; ++k) std::cout << ',' << all[rank][k];
                std::cout << '\n';
            }
        }
    }
}

template<bool tail>
void emit_metrics(World w, int rep, int pos, const char* mode, double elapsed,
                  SolveUsage start, SolveUsage end, const std::vector<HybridTimes>& stats)
{
    using Record = std::array<double, tail ? 19 : 12>;
    Record sample{elapsed, end.cpu-start.cpu, end.voluntary-start.voluntary,
                  end.involuntary-start.involuntary, end.minor-start.minor, end.major-start.major};
    if (!stats.empty()) {
        sample[6] = stats[0].exchange;
        sample[7] = stats[0].compute;
        sample[8] = stats[0].finish;
        for (std::size_t i=1; i<stats.size(); ++i) {
            sample[9] = std::max(sample[9], stats[i].compute);
            sample[10] += stats[i].finish/(stats.size()-1);
        }
        for (const auto& t : stats) sample[11] += t.rows;
        if constexpr (tail) {
            sample[12] = stats[0].bulk_wait;
            sample[13] = stats[0].edge_wait;
            sample[14] = stats[0].edge_mpi;
            sample[15] = stats[0].blocks;
            for (const auto& t : stats) sample[16] = std::max(sample[16], t.max_wait);
            for (std::size_t i=1; i<stats.size(); ++i) {
                sample[17] += stats[i].bulk_wait/(stats.size()-1);
                sample[18] += stats[i].edge_wait/(stats.size()-1);
            }
        }
    }
    std::vector<Record> all(w.size);
    MPI_Gather(sample.data(), sample.size(), MPI_DOUBLE, all.data(), sample.size(), MPI_DOUBLE,
               0, MPI_COMM_WORLD);
    if (!w.rank) {
        for (int rank=0; rank<w.size; ++rank) {
            std::cout << "metrics," << rep << ',' << pos << ',' << mode << ',' << rank;
            for (double v : all[rank]) std::cout << ',' << v;
            std::cout << '\n';
        }
    }
}

void measure(World w, int nx, int ny, int steps, int team, bool reverse,
             std::string_view experiment, Block8Timing candidate)
{
    constexpr Schedule old_modes[]{Schedule::baseline, Schedule::overlap,
                               Schedule::combined, Schedule::adaptive_v1};
    constexpr const char* old_names[]{"baseline", "overlap", "combined", "adaptive"};
    constexpr Schedule compare_modes[]{Schedule::combined, Schedule::adaptive_v1,
                                       Schedule::expanded, Schedule::adaptive_v2};
    constexpr const char* compare_names[]{"combined", "legacy", "expanded", "adaptive"};
    constexpr Schedule budget_modes[]{Schedule::combined, Schedule::adaptive_v2,
                                      Schedule::step_budget, Schedule::adaptive_v3};
    constexpr const char* budget_names[]{"combined", "v2", "steps", "adaptive"};
    constexpr Schedule local_modes[]{Schedule::combined, Schedule::adaptive_v2,
                                     Schedule::adaptive_v3, Schedule::adaptive_v31};
    constexpr const char* local_names[]{"combined", "v2", "adaptive", "lite"};
    constexpr Schedule stable_modes[]{Schedule::adaptive_v31, Schedule::damped,
                                      Schedule::wave, Schedule::blend};
    constexpr const char* stable_names[]{"lite", "damped", "wave", "blend"};
    constexpr Schedule tail_modes[]{Schedule::blend, Schedule::early, Schedule::tile4, Schedule::tile8};
    constexpr const char* tail_names[]{"blend", "early", "tile4", "tile8"};
    constexpr Schedule front_modes[]{Schedule::blend, Schedule::tile8, Schedule::front4, Schedule::front8};
    constexpr const char* front_names[]{"blend", "tile8", "front4", "front8"};
    constexpr Schedule cadence_modes[]{Schedule::front4, Schedule::feedback,
                                        Schedule::periodic, Schedule::steady8};
    constexpr const char* cadence_names[]{"fixed", "once", "periodic", "steady8"};
    const bool timing = experiment == "timing-time" || experiment == "cap-time";
    candidate.relax_cap = experiment == "cap-time";
    constexpr const char* timing_names[]{"base", "chosen"};
    const bool cadence = experiment == "cadence-time";
    const bool front = experiment == "front-time" || experiment == "front-diagnose";
    const bool tail = front || experiment == "tail-time" || experiment == "tail-diagnose";
    const bool profile = experiment == "front-diagnose" || experiment == "stable-diagnose" || experiment == "tail-diagnose";
    const bool stable = tail || profile || experiment == "stable-time";
    const bool local = experiment == "local-time";
    const bool diagnostic = profile || experiment == "diagnose" || experiment == "budget-diagnose";
    const bool budget = experiment == "budget-time" || experiment == "budget-diagnose";
    const auto* modes = experiment.empty() ? old_modes : (budget ? budget_modes : compare_modes);
    if (local) modes = local_modes;
    const auto* names = experiment.empty() ? old_names : (budget ? budget_names : compare_names);
    if (local) names = local_names;
    if (stable) {
        names = stable_names;
        modes = stable_modes;
    }
    if (tail) {
        names = front ? front_names : tail_names;
        modes = front ? front_modes : tail_modes;
    }
    if (cadence) {
        names = cadence_names;
        modes = cadence_modes;
    }
    if (timing) names = timing_names;
    constexpr int order[]{0, 1, 3, 2};
    const Partition part(w, nx+2, ny);
    const auto rate = experiment_rate(nx, ny);
    std::optional<Field> reference, result;
    if (w.rank == 0) {
        reference = experiment_field(nx, ny);
        result.emplace(nx+2, ny+2);
        std::cout << std::setprecision(17);
    }
    Field initial(nx+2, part.owned+2);
    scatter(w, part, reference ? &*reference : nullptr, initial);
    if (!w.rank)
        advance(*reference, rate, steps);

    Field f = initial;
    for (int rep = 0; rep <= (diagnostic ? 4 : 8); ++rep) {
        for (int k = 0; k < (timing ? 2 : 4); ++k) {
            const int id = timing ? (k + rep + int(reverse)) % 2
                                  : (order[reverse ? 3-k : k] + rep + int(reverse)) % 4;
            std::vector<AdaptiveDecision> trace;
            // In the budget experiment, avoid timing allocations for the
            // optional audit trail. Keep all real selection costs inside.
            if (budget || local || stable) trace.reserve(1 + steps/adaptive::period);
            std::vector<HybridTimes> stats(profile ? team : 0);
            f = initial;
            MPI_Barrier(MPI_COMM_WORLD);
            const auto before = stable ? usage() : SolveUsage{};
            const double start = MPI_Wtime();
            const Hybrid plan{team, timing ? Schedule::steady8 : modes[id],
                              cadence || timing ? nullptr : &trace, diagnostic, nullptr,
                              timing && id ? candidate : Block8Timing{}};
            if (profile)
                advance_partition<true>(f, part, rate, steps, plan, stats.data());
            else
                advance_partition(f, part, rate, steps, plan);
            const double elapsed = MPI_Wtime() - start;
            const auto after = stable ? usage() : SolveUsage{};
            double wall = 0;
            MPI_Reduce(&elapsed, &wall, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
            double diff[2]{};
            for (int layer = 0; layer < 2; ++layer) {
                gather(w, part, f, result ? &*result : nullptr);
                if (!w.rank) {
                    diff[layer] = max_difference(*result, *reference);
                    if (!(diff[layer] >= 0 && diff[layer] <= 1e-12))
                        throw std::runtime_error("failed two-layer reference check");
                    reference->swap_buffers();
                }
                f.swap_buffers();
            }
            if (!rep) continue;
            if (!w.rank)
                std::cout << "time," << rep << ',' << k+1 << ',' << names[id] << ','
                          << wall << ',' << diff[0] << ',' << diff[1] << '\n';
            if (tail) emit_metrics<true>(w, rep, k+1, names[id], elapsed, before, after, stats);
            else if (stable) emit_metrics<false>(w, rep, k+1, names[id], elapsed, before, after, stats);
            if (!trace.empty())
                emit_decisions(w, rep, k+1, trace, experiment.empty() ? nullptr : names[id]);
        }
    }
}
}

int main(int argc, char** argv)
{
    if (!init_funneled(&argc, &argv)) return 1;
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &w.size);
    try {
        if (argc != 6 && argc != 7 && (argc != 8 || (std::string_view(argv[6]) != "timing-time" &&
                                               std::string_view(argv[6]) != "cap-time")))
            throw std::invalid_argument("usage: hybrid_adaptive NX NY STEPS THREADS A|B [time|diagnose|budget-time|budget-diagnose|local-time|stable-time|stable-diagnose|tail-time|tail-diagnose|front-time|front-diagnose|cadence-time|timing-time STEPS_CSV|cap-time STEPS_CSV]");
        const int nx = parse<int>(argv[1]), ny = parse<int>(argv[2]);
        const int steps = parse<int>(argv[3]), team = parse<int>(argv[4]);
        const std::string_view batch = argv[5];
        check_size(nx, ny);
        if (steps < 1 || steps > 1000000 || team < 1 || team > 1024 ||
            (batch != "A" && batch != "B"))
            throw std::invalid_argument("invalid experiment parameters");
        const std::string_view experiment = argc >= 7 ? argv[6] : "";
        if (argc == 7 && experiment != "time" && experiment != "diagnose" &&
            experiment != "budget-time" && experiment != "budget-diagnose" && experiment != "local-time" &&
            experiment != "stable-time" && experiment != "stable-diagnose" &&
            experiment != "tail-time" && experiment != "tail-diagnose" &&
            experiment != "front-time" && experiment != "front-diagnose" &&
            experiment != "cadence-time")
            throw std::invalid_argument("unknown comparison");
        measure(w, nx, ny, steps, team, batch == "B", experiment,
                argc == 8 ? Block8Timing(argv[7]) : Block8Timing{});
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
