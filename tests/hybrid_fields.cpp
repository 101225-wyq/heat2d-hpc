#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include <algorithm>
#include <iostream>

int main(int argc, char** argv)
{
    using namespace heat2d;
    using namespace heat2d::distributed;
    if (!init_funneled(&argc, &argv))
        return 1;
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &w.size);
    try {
        if (argc != 2)
            throw std::invalid_argument("expected thread count");
        Hybrid plan{parse<int>(argv[1])};
        int cases = 0;
        double worst = 0;
        for (int nx : {1, 13, 257}) {
            for (int ny : {w.size, 2*w.size, 2*w.size+1, 8*w.size+3, 64*w.size+1}) {
                const Partition part(w, nx+2, ny);
                const auto r = experiment_rate(nx, ny);
                Field global = experiment_field(nx, ny);
                // Break symmetry exactly at the first rank boundary.
                global.set_inside(nx, part.counts.front()/(nx+2), -0.75);
                Field initial(nx+2, part.owned+2);
                scatter(w, part, &global, initial);
                for (int steps : {0, 1, 2, 7, 18}) {
                    Field ref = global;
                    advance(ref, r, steps);
                    for (auto mode : hybrid_modes) {
                        plan.schedule = mode;
                        for (bool profile : {false, true}) {
                            Field f = initial;
                            const auto* expected = steps % 2 ? f.next() : f.current();
                            std::vector<HybridTimes> stats(plan.threads);
                            auto integrate = [&](int count) {
                                if (profile) {
                                    advance_partition<true>(f, part, r, count, plan, stats.data());
                                    long long rows = 0;
                                    for (const auto& t : stats)
                                        rows += t.rows;
                                    if (rows != static_cast<long long>(part.owned)*count)
                                        throw std::runtime_error("inconsistent row totals");
                                } else
                                    advance_partition(f, part, r, count, plan);
                            };
                            // Re-enter after an odd step to catch stale halo or buffer state.
                            if (steps == 18) {
                                integrate(7);
                                integrate(11);
                            } else {
                                integrate(steps);
                            }
                            if (f.current() != expected)
                                throw std::runtime_error("wrong buffer after hybrid advance");

                            Field result(nx+2, ny+2);
                            for (int layer = 0; layer < 2; ++layer) {
                                gather(w, part, f, &result);
                                if (w.rank == 0) {
                                    const double diff = max_difference(result, ref);
                                    if (diff > 1e-12)
                                        throw std::runtime_error("hybrid field differs from serial");
                                    worst = std::max(worst, diff);
                                }
                                f.swap_buffers();
                                ref.swap_buffers();
                            }
                            ++cases;
                        }
                    }
                }
            }
        }
        if (w.rank == 0)
            std::cout << "ranks=" << w.size << " threads=" << plan.threads
                      << " cases=" << cases << " max_abs_diff=" << worst << '\n';
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
