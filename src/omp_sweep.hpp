#pragma once
#include "heat2d/openmp.hpp"
#include <utility>
#include <omp.h>
#include <stdexcept>

namespace heat2d::detail {
template<auto row>
static int advance_omp_rows(Field& f, Diffusion r, int steps)
{
    if (steps < 0)
        throw std::invalid_argument("steps must be nonnegative");
    int threads = 0;
    const int cols = f.cols(), rows = f.rows();
    #pragma omp parallel default(none) shared(f, threads) firstprivate(steps, cols, rows, r)
    {
        #pragma omp master
        threads = omp_get_num_threads();

        for (int step = 0; step < steps; ++step) {
            const double* old = f.current();
            double* dest = f.next();
            #pragma omp for schedule(static)
            for (int j = 1; j < rows - 1; ++j) {
                const auto offset = static_cast<std::size_t>(j) * cols;
                row(old + offset, dest + offset, cols, r);
            }
            // The for barrier completes all writes before swap. The single
            // barrier makes the new current buffer visible to the whole team.
            #pragma omp single
            f.swap_buffers();
        }
    }
    return threads;
}

template<auto row>
static int advance_omp_local_rows(Field& f, Diffusion r, int steps)
{
    if (steps < 0)
        throw std::invalid_argument("steps must be nonnegative");
    int threads = 0;
    const int cols = f.cols(), rows = f.rows();
    double* old = f.exchange_data();
    double* dest = f.next();
    #pragma omp parallel default(none) shared(threads) firstprivate(steps, cols, rows, r, old, dest)
    {
        #pragma omp master
        threads = omp_get_num_threads();
        for (int step = 0; step < steps; ++step) {
            #pragma omp for schedule(static)
            for (int j = 1; j < rows - 1; ++j) {
                const auto offset = static_cast<std::size_t>(j) * cols;
                row(old + offset, dest + offset, cols, r);
            }
            // The for barrier protects the shared data. Each thread now
            // swaps its own pointers, without modifying the Field object.
            std::swap(old, dest);
        }
    }
    if (steps % 2)
        f.swap_buffers();
    return threads;
}
}
