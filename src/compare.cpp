#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/openmp.hpp"
#include <chrono>
#include <iostream>
#include <omp.h>

// Rotate the first variant every trial. All runs reuse the same two allocations.
int main(int argc, char** argv) try
{
    using namespace heat2d;
    if (argc != 5)
        throw std::invalid_argument("usage: heat2d_compare serial|omp N steps repeats");
    const std::string_view mode = argv[1];
    const int n = parse<int>(argv[2]), steps = parse<int>(argv[3]), repeats = parse<int>(argv[4]);
    if ((mode != "serial" && mode != "omp") || steps < 1 || repeats < 1 || repeats > 10000)
        throw std::invalid_argument("invalid backend, steps or repeats");

    const auto r = experiment_rate(n, n);
    const Field initial = experiment_field(n, n);
    Field expected = initial;
    advance(expected, r, steps);
    Field f = initial;
    const bool parallel = mode == "omp";
    const int threads = parallel ? omp_get_max_threads() : 1;
    const int variants = parallel ? 2 : 5;
    const int depths[] = {0, 1, 2, 4, 8};
    std::cout << "n,steps,variant,threads,depth,repeat,position,seconds,max_abs_diff\n"
              << std::setprecision(17);
    using Clock = std::chrono::steady_clock;
    for (int trial = 0; trial <= repeats; ++trial) {
        for (int pos = 0; pos < variants; ++pos) {
            const int id = (pos + trial) % variants;
            const int depth = parallel ? 0 : depths[id];
            const char* name = parallel ? (id ? "local" : "omp") : (id ? "blocked" : "serial");
            int actual = 1;
            f = initial;
            const auto start = Clock::now();
            if (parallel)
                actual = (id ? advance_omp_local : advance_omp)(f, r, steps);
            else if (depth)
                advance_blocked(f, r, steps, depth);
            else
                advance(f, r, steps);
            const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
            const double diff = max_difference(f, expected);
            if (diff > 1e-12 || !(seconds > 0) || actual != threads)
                throw std::runtime_error("incorrect result, duration or team size");
            if (trial)
                std::cout << n << ',' << steps << ',' << name << ',' << threads << ','
                          << depth << ',' << trial << ',' << pos + 1 << ',' << seconds
                          << ',' << diff << '\n';
        }
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
