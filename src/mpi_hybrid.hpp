#pragma once
#include "mpi_domain.hpp"
#include "adaptive_policy.hpp"
#include "mpi_thread.hpp"
#include <charconv>
#include <algorithm>
#include <utility>
#include <array>
#include <string_view>
#include <thread>

namespace heat2d::distributed {
enum class Schedule { baseline, local, linear, split, overlap, alternating, weighted, combined,
                      adaptive_v1, expanded, adaptive_v2, step_budget, adaptive_v3, adaptive_v31,
                      damped, wave, blend, early, tile4, tile8, front4, front8,
                      nonnegative, feedback, periodic, steady8, adaptive = periodic };
// Keep the eight fixed modes in their original benchmark order.
inline constexpr std::array hybrid_modes{
    Schedule::baseline, Schedule::local, Schedule::linear, Schedule::split,
    Schedule::overlap, Schedule::alternating, Schedule::weighted, Schedule::combined
};
inline constexpr std::array<std::string_view, hybrid_modes.size()> hybrid_names{
    "baseline", "local", "linear", "split", "overlap", "alternating", "weighted", "combined"
};

inline Schedule parse_schedule(std::string_view name)
{
    if (name == "adaptive-v1") return Schedule::adaptive_v1;
    if (name == "adaptive-v2") return Schedule::adaptive_v2;
    if (name == "adaptive-v3") return Schedule::adaptive_v3;
    if (name == "adaptive-v3.1") return Schedule::adaptive_v31;
    if (name == "adaptive-v3.2") return Schedule::blend;
    if (name == "adaptive-v3.3") return Schedule::front4;
    if (name == "adaptive-once") return Schedule::feedback;
    if (name == "adaptive-block8") return Schedule::steady8;
    if (name == "adaptive") return Schedule::adaptive;
    for (std::size_t i = 0; i < hybrid_names.size(); ++i)
        if (name == hybrid_names[i])
            return hybrid_modes[i];
    throw std::invalid_argument("usage: --schedule baseline|local|linear|split|overlap|alternating|weighted|combined|adaptive-v1|adaptive-v2|adaptive-v3|adaptive-v3.1|adaptive-v3.2|adaptive-v3.3|adaptive-once|adaptive-block8|adaptive");
}

struct SplitSample {
    int blocks, before, after;
    double primary, worker, exchange;
};

// Absolute step numbers within a short solve. A zero slot ends the list.
class Block8Timing {
    std::array<int,3> steps_{8,24,0};
public:
    bool relax_cap = false;
    Block8Timing() = default;
    explicit Block8Timing(std::string_view spec) : steps_{} {
        int last = 0;
        for (int& step : steps_) {
            const auto comma = spec.find(',');
            const auto token = spec.substr(0,comma);
            if (token.empty()) break;
            const auto result = std::from_chars(token.data(),token.data()+token.size(),step);
            if (result.ec!=std::errc{} || result.ptr!=token.data()+token.size() ||
                step<=last || step%8 || step>adaptive::budget_steps(false)-16) break;
            if (comma==std::string_view::npos) return;
            last = step;
            spec.remove_prefix(comma+1);
        }
        throw std::invalid_argument("expected 1..3 increasing adjustment steps, multiples of 8 in [8,176]");
    }
    const std::array<int,3>& steps() const { return steps_; }
};

struct Hybrid {
    int threads;
    Schedule schedule = Schedule::baseline;
    std::vector<AdaptiveDecision>* trace = nullptr;
    bool time_reductions = false;
    std::vector<SplitSample>* splits = nullptr;
    Block8Timing timing{};
};

// Per-thread totals in seconds. Adaptive policies also use these internally.
struct HybridTimes {
    double exchange = 0;
    double ready = 0;
    double compute = 0;
    double finish = 0;
    // Only the temporal blocks contribute to these two barrier timers.
    double bulk_wait = 0, edge_wait = 0, max_wait = 0, edge_mpi = 0;
    long long blocks = 0;
    long long rows = 0;
    std::thread::id owner{};
};

namespace hybrid_detail {
// Visit rows in order n,1,...,n-1. Give at least two slots to thread zero
// when possible. Only its stencil may read the incoming halos.
struct Slots {
    int first, end;
};

inline Slots contiguous(int n, int team, int id)
{
    const int first = id*(n/team) + std::min(id, n%team);
    return {first, first + n/team + (id < n%team)};
}

inline Slots slots(int n, int team, int id, bool weighted = false, int transfer = 0)
{
    // Give the MPI caller a 1/16 discount, keeping both edges on it.
    // This is a fixed experimental weight, not an auto-tuned threshold.
    const int share = n/team + (n%team != 0);
    const int shift = weighted && team > 1 ? share/16 : transfer;
    const int primary = std::min(n, std::max(2, share-shift));
    if (!id)
        return {0, primary};
    const auto rest = contiguous(n-primary, team-1, id-1);
    return {primary + rest.first, primary + rest.end};
}

template<Schedule mode, bool profile>
void run(Field& f, const Partition& part, Diffusion r, int steps, int threads,
         HybridTimes* stats, int transfer = 0)
{
    const int cols = f.cols(), owned = part.owned;
    double* old = f.exchange_data();
    double* dest = f.next();
    int actual = 0;
    #pragma omp parallel default(none) num_threads(threads) \
        shared(f, part, actual, stats) firstprivate(cols, owned, r, steps, old, dest, transfer)
    {
        const int id = omp_get_thread_num();
        const int team = omp_get_num_threads();
        constexpr bool workshare = mode == Schedule::baseline || mode == Schedule::local;
        constexpr bool wait = workshare || mode == Schedule::linear || mode == Schedule::split;
        constexpr bool alternate = mode == Schedule::alternating || mode == Schedule::combined;
        constexpr bool weighted = mode == Schedule::weighted || mode == Schedule::combined;
        const auto chunk = mode == Schedule::linear ? contiguous(owned, team, id)
                                                     : slots(owned, team, id, weighted, transfer);
        if (!id)
            actual = team;
        HybridTimes times;
        for (int step = 0; step < steps; ++step) {
            double start = 0;
            if constexpr (profile)
                start = omp_get_wtime();
            if (!id) {
                if constexpr (mode == Schedule::baseline)
                    exchange(f, part);
                else
                    exchange(old, cols, part);
                if constexpr (profile) {
                    const double now = omp_get_wtime();
                    times.exchange += now - start;
                    start = now;
                }
            }
            if constexpr (wait) {
                #pragma omp barrier
                if constexpr (profile) {
                    const double now = omp_get_wtime();
                    times.ready += now - start;
                    start = now;
                }
            }
            if constexpr (workshare) {
                // Keep the original static schedule. The diagnostic version
                // uses an explicit loop-end barrier to time it separately.
                if constexpr (mode == Schedule::baseline) {
                    old = f.exchange_data();
                    dest = f.next();
                }
                if constexpr (profile) {
                    #pragma omp for schedule(static) nowait
                    for (int j = 1; j <= owned; ++j) {
                        const auto k = static_cast<std::size_t>(j) * cols;
                        update_row(old+k, dest+k, cols, r);
                        ++times.rows;
                    }
                } else {
                    #pragma omp for schedule(static)
                    for (int j = 1; j <= owned; ++j) {
                        const auto k = static_cast<std::size_t>(j) * cols;
                        update_row(old+k, dest+k, cols, r);
                    }
                }
            } else {
                // linear waits before reading halos. For all rotated layouts
                // only thread zero can reach a halo-dependent row.
                // Alternate row direction, never the contiguous column loop.
                const bool backwards = alternate && (step % 2);
                if constexpr (profile)
                    times.rows += chunk.end - chunk.first;
                for (int slot = chunk.first; slot < chunk.end; ++slot) {
                    const int q = backwards ? chunk.end-1-(slot-chunk.first) : slot;
                    const int j = mode == Schedule::linear ? q+1 : (q ? q : owned);
                    const auto k = static_cast<std::size_t>(j) * cols;
                    update_row(old+k, dest+k, cols, r);
                }
            }
            if constexpr (profile) {
                const double now = omp_get_wtime();
                times.compute += now - start;
                start = now;
            }
            if constexpr (profile || !workshare) {
                #pragma omp barrier
            }
            if constexpr (profile)
                times.finish += omp_get_wtime() - start;

            if constexpr (mode == Schedule::baseline) {
                if (!id)
                    f.swap_buffers();
            } else {
                // No shared Field access until the end of the parallel region.
                std::swap(old, dest);
            }
        }
        if constexpr (profile) {
            times.owner = std::this_thread::get_id();
            stats[id] = times;
        }
    }
    if (actual != threads)
        throw std::runtime_error("hybrid team size does not match requested threads");
    if constexpr (mode != Schedule::baseline)
        if (steps % 2)
            f.swap_buffers();
}

// Even depth leaves A current and B one step behind. Only the primary
// calls MPI. At depth > 2, the caller guarantees disjoint interface cones.
template<bool profile, int depth = 2, bool early = false, bool front = false>
void run_blocks(Field& f, const Partition& part, Diffusion r, int blocks, int threads,
               HybridTimes* stats, int transfer)
{
    static_assert(!front || depth >= 4);
    static_assert(depth == 2 || (early && (depth == 4 || depth == 8)));
    const int cols = f.cols(), n = part.owned;
    double* a = f.exchange_data();
    double* b = f.next();
    int actual = 0;
    #pragma omp parallel default(none) num_threads(threads) shared(part, actual, stats) \
        firstprivate(cols, n, r, blocks, a, b, transfer)
    {
        const int id = omp_get_thread_num(), team = omp_get_num_threads();
        if (!id) actual = team;
        const auto s = slots(n, team, id, false, transfer);
        // In the paired control, two slots are reserved for the MPI edge rows.
        // Front-loaded exchange puts D rows of the primary strip at
        // the far end. This gives every thread exactly one interface.
        const int lo = front ? (id ? s.first+1-depth : 1) : std::max(2,s.first);
        const int hi = front ? s.end+1-depth : s.end;
        HybridTimes times;
        const auto row = [&](const double* src, double* dst, int j) {
            const auto k = static_cast<std::size_t>(j)*cols;
            update_row(src+k, dst+k, cols, r);
        };
        for (int step = 0; step < blocks; ++step) {
            for (int stage = 0; stage < 2; ++stage) {
                auto* src = stage ? b : a;
                auto* dst = stage ? a : b;
                double start = 0;
                if constexpr (profile) start = omp_get_wtime();
                auto halos = [&](double* u) {
                    if constexpr (profile) {
                        const double before = omp_get_wtime();
                        times.compute += before-start;
                        exchange(u, cols, part);
                        start = omp_get_wtime();
                        times.exchange += start-before;
                        if (stage) times.edge_mpi += start-before;
                    } else {
                        exchange(u, cols, part);
                    }
                };
                if (!stage) {
                    if (!id) {
                        if constexpr (front) {
                            // Complete shrinking triangles at both MPI edges.
                            // Each next halo exchange needs only their tips.
                            for (int k = 0; k < depth; ++k) {
                                auto* in = k%2 ? b : a;
                                auto* out = k%2 ? a : b;
                                halos(in);
                                for (int j = 1; j <= depth-k; ++j) {
                                    row(in, out, j);
                                    row(in, out, n+1-j);
                                }
                            }
                        } else {
                            halos(a);
                            row(a, b, 1);
                            row(a, b, n);
                            // The send rows are final. No other thread reads
                            // either of the incoming ghost rows.
                            if constexpr (early) halos(b);
                        }
                    }
                    const bool triangle = front && !id;
                    for (int j = triangle ? depth+1 : lo; j < hi; ++j) {
                        row(a, b, j);
                        // Interior strips cover [lo+k, hi-k). The last read of
                        // (j-k) by its last neighbour has just finished.
                        for (int k = 1; k < depth; ++k) {
                            if (!triangle && j-lo < 2*k) break;
                            row(k%2 ? b : a, k%2 ? a : b, j-k);
                        }
                    }
                } else if constexpr (depth == 2) {
                    if (!id) {
                        if constexpr (!early) halos(src);
                        row(src, dst, 1);
                        row(src, dst, n);
                    }
                    if (lo < hi) {
                        row(src, dst, lo);
                        if (hi-lo > 1) row(src, dst, hi-1);
                    }
                } else {
                    // The front variant assigns one right interface to
                    // each thread. Otherwise workers repair left interfaces
                    // and the primary repairs both MPI ends. In each case
                    // the cones stay disjoint through the final level.
                    for (int k = 1; k < depth; ++k) {
                        auto* in = k%2 ? b : a;
                        auto* out = k%2 ? a : b;
                        if constexpr (front) {
                            for (int j = hi-k; j < hi+k; ++j) row(in, out, j);
                        } else if (!id) {
                            if (k > 1) halos(in);
                            for (int j = 1; j <= k+1; ++j) {
                                row(in, out, j);
                                row(in, out, n+1-j);
                            }
                        } else {
                            for (int j = lo-k; j < lo+k; ++j) row(in, out, j);
                        }
                    }
                }
                if constexpr (profile) {
                    const double now = omp_get_wtime();
                    times.compute += now-start;
                    start = now;
                }
                #pragma omp barrier
                if constexpr (profile) {
                    const double wait = omp_get_wtime()-start;
                    times.finish += wait;
                    (stage ? times.edge_wait : times.bulk_wait) += wait;
                    times.max_wait = std::max(times.max_wait, wait);
                }
            }
        }
        if constexpr (profile) {
            times.blocks = blocks;
            times.rows = 1LL*depth*blocks*(s.end-s.first);
            times.owner = std::this_thread::get_id();
            stats[id] = times;
        }
    }
    if (actual != threads)
        throw std::runtime_error("hybrid team size does not match requested threads");
}

// All timing windows advance the real field. Only ranks' local row splits
// may differ. Every choice affecting MPI call order uses shared inputs.
template<bool profile>
void adapt(Field& f, const Partition& part, Diffusion r, int steps, Hybrid plan,
           HybridTimes* stats)
{
    const int team = plan.threads, cols = f.cols();
    // The partition is replicated. Its first and last ranks own the most
    // and fewest rows, so every rank takes the same branch without a vote.
    const bool layout = adaptive::viable(static_cast<int>(part.counts.size()), team,
                                         part.counts.back()/cols);
    const bool reverse = adaptive::try_reverse(cols, part.counts.front()/cols, team);
    const bool feedback = plan.schedule == Schedule::feedback || plan.schedule == Schedule::periodic ||
                          plan.schedule == Schedule::nonnegative;
    const bool candidate = plan.schedule == Schedule::steady8;
    const bool front = candidate || feedback || plan.schedule == Schedule::front4 ||
                       plan.schedule == Schedule::front8;
    const bool early = front || plan.schedule == Schedule::early || plan.schedule == Schedule::tile4 ||
                       plan.schedule == Schedule::tile8;
    const bool paired = early || plan.schedule == Schedule::wave || plan.schedule == Schedule::blend;
    const bool damp = early || plan.schedule == Schedule::damped || plan.schedule == Schedule::blend;
    const bool local = paired || damp || plan.schedule == Schedule::adaptive_v31;
    const bool lite = local &&
                      adaptive::local_probe(steps, cols, part.counts.front()/cols, team);
    // Use the smallest rank for a common depth, including uneven partitions.
    const bool measured8 = candidate && lite && team == 2 && part.counts.back()/cols >= 128;
    const bool budget = local || plan.schedule == Schedule::adaptive_v3 ||
                        plan.schedule == Schedule::step_budget;
    const int minimum = budget ? adaptive::budget_steps(reverse || plan.schedule == Schedule::step_budget)
                               : adaptive::min_steps;
    if (!layout || (steps < minimum && !lite)) {
        const bool fixed = layout && steps > 0 && budget;
        if (fixed)
            run<Schedule::combined, profile>(f, part, r, steps, team, stats);
        else
            run<Schedule::baseline, profile>(f, part, r, steps, team, stats);
        if (plan.trace)
            plan.trace->push_back(AdaptiveDecision{steps, 0, fixed ? 4 : 0});
        return;
    }
    std::vector<HybridTimes> sample(team);
    if constexpr (profile)
        std::fill_n(stats, team, HybridTimes{});
    auto collect = [&] {
        if constexpr (profile) {
            for (int i = 0; i < team; ++i) {
                stats[i].exchange += sample[i].exchange;
                stats[i].ready += sample[i].ready;
                stats[i].compute += sample[i].compute;
                stats[i].finish += sample[i].finish;
                stats[i].bulk_wait += sample[i].bulk_wait;
                stats[i].edge_wait += sample[i].edge_wait;
                stats[i].edge_mpi += sample[i].edge_mpi;
                stats[i].max_wait = std::max(stats[i].max_wait, sample[i].max_wait);
                stats[i].blocks += sample[i].blocks;
                stats[i].rows += sample[i].rows;
                stats[i].owner = sample[i].owner;
            }
        }
    };
    int incumbent = 4, retained = 0;
    while (steps) {
        AdaptiveDecision d;
        d.steps = adaptive::epoch(steps, minimum);
        auto advance_window = [&](int id, int count) {
            if (id == 0)
                run<Schedule::baseline, profile>(f, part, r, count, team, sample.data());
            else if (id == 4)
                run<Schedule::combined, profile>(f, part, r, count, team, sample.data());
            else if (id == 3)
                run<Schedule::alternating, profile>(f, part, r, count, team, sample.data(), d.shift);
            else
                run<Schedule::overlap, profile>(f, part, r, count, team, sample.data(),
                                                id == 2 ? d.shift : 0);
            collect();
        };
        auto reduce = [&](const void* from, void* to, int count, MPI_Datatype type) {
            const double start = plan.time_reductions ? MPI_Wtime() : 0;
            MPI_Allreduce(from, to, count, type, MPI_MAX, MPI_COMM_WORLD);
            if (plan.time_reductions)
                d.reduction_time += MPI_Wtime() - start;
            ++d.reductions;
        };
        auto probe = [&] {
            run<Schedule::overlap, true>(f, part, r, adaptive::probe, team, sample.data());
            collect();
            d.mpi = sample[0].exchange;
            d.primary = sample[0].compute;
            for (int i = 1; i < team; ++i)
                d.worker = std::max(d.worker, sample[i].compute);
            d.shift = adaptive::transfer(part.owned, team, d.mpi, d.primary, d.worker);
        };
        if (measured8) {
            // Start evenly. Cut only on completed blocks, and only if the
            // new split will be used for at least one more complete block.
            for (int step : plan.timing.steps()) {
                if (!step || step+8>d.steps) break;
                const int blocks = (step-d.prefix)/8;
                run_blocks<true,8,true,true>(f, part, r, blocks, team, sample.data(), d.shift);
                collect();
                d.prefix += 8*blocks;
                d.primary = sample[0].compute;
                d.worker = sample[1].compute;
                d.mpi = sample[0].exchange;
                const int next = adaptive::feedback_shift(part.owned, d.shift, d.primary,
                                                          d.worker, d.mpi, true, plan.timing.relax_cap);
                if (plan.splits)
                    plan.splits->push_back({blocks,d.shift,next,d.primary,d.worker,d.mpi});
                d.shift = next;
            }
            d.choice = 2;
        } else if (lite) {
            // Only change the local split. No rank changes the exchange order.
            probe();
            const int share = (part.owned + team - 1) / team;
            d.shift = adaptive::local_shift(d.shift, share, damp);
            d.prefix = adaptive::probe;
            d.choice = 2;
        } else if (budget || plan.schedule == Schedule::adaptive_v2) {
            // All ranks share the same schedule. Their row counts need not be.
            const int variable = reverse ? 3 : 2;
            const int challenger = incumbent == 4 ? variable : 4;
            if (incumbent == 4) {
                probe();
                const int share = (part.owned + team - 1) / team;
                d.shift = std::min(d.shift, share/8);
                d.prefix = adaptive::probe;
            } else {
                // Retain the actual split, not just its schedule ID.
                d.shift = retained;
            }
            // Two forward/backward pairs per candidate, in opposite orders.
            // The middle two windows stay separate to preserve paired samples.
            const int order[]{incumbent, challenger, challenger, incumbent};
            std::array<double,adaptive::windows> local{};
            for (int k = 0; k < adaptive::windows; ++k) {
                const double start = MPI_Wtime();
                advance_window(order[k], adaptive::pair_width);
                local[k] = MPI_Wtime() - start;
            }
            reduce(local.data(), d.pairs.data(), adaptive::windows, MPI_DOUBLE);
            d.choice = adaptive::switch_wins(d.pairs) ? challenger : incumbent;
            d.prefix += adaptive::windows * adaptive::pair_width;
            incumbent = d.choice;
            retained = d.shift;
        } else {
            advance_window(1, 2);
            probe();
            int largest = 0;
            reduce(&d.shift, &largest, 1, MPI_INT);
            std::array<int,5> candidates{0, 1};
            int count = 2;
            if (largest) candidates[count++] = 2;
            if (reverse) candidates[count++] = 3;
            if (plan.schedule == Schedule::expanded) candidates[count++] = 4;
            // A reverse candidate must be scored on complete forward/backward pairs.
            const bool pairs = reverse || plan.schedule == Schedule::expanded;
            const int width = pairs ? 2*std::max(1, d.steps / 192)
                                    : std::clamp(d.steps / 96, 1, 5);
            std::array<std::array<double,3>,5> samples{};
            for (int round = 0; round < 3; ++round) {
                for (int k = 0; k < count; ++k) {
                    const int id = candidates[(round + k) % count];
                    const double t0 = MPI_Wtime();
                    advance_window(id, width);
                    const double elapsed = MPI_Wtime() - t0;
                    reduce(&elapsed, &samples[id][round], 1, MPI_DOUBLE);
                }
            }
            for (int i = 0; i < count; ++i) {
                const int id = candidates[i];
                auto& times = samples[id];
                std::sort(times.begin(), times.end());
                d.scores[id] = times[1];
            }
            d.choice = adaptive::choose(d.scores);
            d.prefix = 2 + adaptive::probe + 3*count*width;
        }
        const int rest = d.steps - d.prefix;
        if (lite && paired) {
            const int requested = (measured8 || plan.schedule == Schedule::tile8 ||
                                   plan.schedule == Schedule::front8) ? 8 :
                                  (plan.schedule == Schedule::tile4 || front) ? 4 : 2;
            const int depth = adaptive::tile_depth(requested, part.counts.back()/cols, team);
            if (depth == 8) {
                // Keep the same timed kernel after the last decision. No more
                // split changes or window boundaries for the remaining blocks.
                if (measured8)
                    run_blocks<true,8,true,true>(f, part, r, rest/8, team, sample.data(), d.shift);
                else if (front)
                    run_blocks<profile,8,true,true>(f, part, r, rest/8, team, sample.data(), d.shift);
                else
                    run_blocks<profile,8,true>(f, part, r, rest/8, team, sample.data(), d.shift);
                collect();
            }
            const int tail = rest % depth;
            if (depth == 4 || tail >= 4) {
                int count = (depth == 4 ? rest : tail)/4;
                int shift = d.shift;
                // Each window ends on the current time layer, after all
                // interfaces are complete. Moving a split changes no halo.
                if (feedback && team == 2 && part.counts.back()/cols >= 128) {
                    int window = 2;
                    while (count > window) {
                        run_blocks<true,4,true,true>(f, part, r, window, team, sample.data(), shift);
                        collect();
                        count -= window;
                        const int next = adaptive::feedback_shift(part.owned,shift,
                            sample[0].compute,sample[1].compute,sample[0].exchange,
                            plan.schedule != Schedule::nonnegative);
                        if (plan.splits)
                            plan.splits->push_back({window,shift,next,sample[0].compute,
                                                    sample[1].compute,sample[0].exchange});
                        shift = next;
                        if (plan.schedule != Schedule::periodic) break;
                        window = 4;
                    }
                }
                // Keep the original split for a possible 1-3 step tail.
                if (front)
                    run_blocks<profile,4,true,true>(f, part, r, count, team, sample.data(), shift);
                else
                    run_blocks<profile,4,true>(f, part, r, count, team, sample.data(), shift);
                collect();
            }
            const int twos = (depth == 2 ? rest : tail%4)/2;
            if (twos) {
                if (early)
                    run_blocks<profile,2,true>(f, part, r, twos, team, sample.data(), d.shift);
                else
                    run_blocks<profile>(f, part, r, twos, team, sample.data(), d.shift);
                collect();
            }
            if (rest%2) advance_window(d.choice, 1);
        } else {
            advance_window(d.choice, rest);
        }
        if (plan.trace)
            plan.trace->push_back(d);
        steps -= d.steps;
    }
}
}

template<bool profile = false>
inline void advance_partition(Field& f, const Partition& part, Diffusion r,
                              int steps, Hybrid plan, HybridTimes* stats = nullptr)
{
    if (steps < 0 || plan.threads < 1 || (profile && !stats))
        throw std::invalid_argument("invalid hybrid steps, threads or profile storage");
    using namespace hybrid_detail;
    switch (plan.schedule) {
    case Schedule::adaptive_v1:
    case Schedule::expanded:
    case Schedule::adaptive_v2:
    case Schedule::adaptive_v31:
    case Schedule::damped:
    case Schedule::wave:
    case Schedule::early:
    case Schedule::tile4:
    case Schedule::nonnegative:
    case Schedule::feedback:
    case Schedule::steady8:
    case Schedule::periodic:
    case Schedule::front4:
    case Schedule::front8:
    case Schedule::tile8:
    case Schedule::blend:
    case Schedule::step_budget:
    case Schedule::adaptive_v3:
        return adapt<profile>(f, part, r, steps, plan, stats);
    case Schedule::baseline:
        return run<Schedule::baseline, profile>(f, part, r, steps, plan.threads, stats);
    case Schedule::local:
        return run<Schedule::local, profile>(f, part, r, steps, plan.threads, stats);
    case Schedule::linear:
        return run<Schedule::linear, profile>(f, part, r, steps, plan.threads, stats);
    case Schedule::split:
        return run<Schedule::split, profile>(f, part, r, steps, plan.threads, stats);
    case Schedule::overlap:
        return run<Schedule::overlap, profile>(f, part, r, steps, plan.threads, stats);
    case Schedule::alternating:
        return run<Schedule::alternating, profile>(f, part, r, steps, plan.threads, stats);
    case Schedule::weighted:
        return run<Schedule::weighted, profile>(f, part, r, steps, plan.threads, stats);
    case Schedule::combined:
        return run<Schedule::combined, profile>(f, part, r, steps, plan.threads, stats);
    }
    throw std::invalid_argument("invalid hybrid schedule");
}
}
