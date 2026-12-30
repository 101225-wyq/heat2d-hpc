#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/openmp.hpp"
#include <chrono>
#include <iostream>
#include <omp.h>

namespace {
using namespace heat2d;

// Control experiment: change traversal only, keeping the same arithmetic.
void advance_column(Field& f, Diffusion r, int steps)
{
    for (int step = 0; step < steps; ++step) {
        const double* old = f.current();
        double* dest = f.next();
        for (int i = 1; i < f.cols() - 1; ++i)
            for (int j = 1; j < f.rows() - 1; ++j) {
                const auto k = static_cast<std::size_t>(j) * f.cols() + i;
                dest[k] = stencil(old + k, f.cols(), r);
            }
        f.swap_buffers();
    }
}
}

int main(int argc, char** argv) try
{
    if (argc != 6)
        throw std::invalid_argument("usage: heat2d_bench serial|column|omp NX NY STEPS REPEATS");
    const std::string_view backend = argv[1];
    const int nx = parse<int>(argv[2]), ny = parse<int>(argv[3]);
    const int steps = parse<int>(argv[4]), repeats = parse<int>(argv[5]);
    if (steps < 1 || repeats < 1)
        throw std::invalid_argument("steps and repeats must be positive");
    if (backend != "serial" && backend != "column" && backend != "omp")
        throw std::invalid_argument("unknown backend");

    const auto r = experiment_rate(nx, ny);
    const Field initial = experiment_field(nx, ny);
    Field expected = initial;
    advance(expected, r, steps);
    const int requested = backend == "omp" ? omp_get_max_threads() : 1;
    std::cout << "repeat,seconds,max_abs_diff\n" << std::setprecision(17);
    using Clock = std::chrono::steady_clock;
    Field f = initial;
    for (long long trial = 0; trial <= repeats; ++trial) {
        f = initial;
        int actual = 1;
        const auto start = Clock::now();
        if (backend == "omp")
            actual = advance_omp(f, r, steps);
        else if (backend == "column")
            advance_column(f, r, steps);
        else
            advance(f, r, steps);
        const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
        if (actual != requested)
            throw std::runtime_error("OpenMP team size does not match requested size");
        const double diff = max_difference(f, expected);
        if (diff > 1e-12)
            throw std::runtime_error("serial comparison failed");
        if (trial > 0)
            std::cout << trial << ',' << seconds << ',' << diff << '\n';
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
