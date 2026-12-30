#pragma once
#include "heat2d/solver.hpp"
#include <algorithm>
#include <stdexcept>

namespace heat2d::detail {
// Update [first, end) in the next buffer, without advancing the time level.
static inline void update_range(Field& f, Diffusion r, int first, int end)
{
    const int cols = f.cols();
    const double* old = f.current();
    double* dest = f.next();
    for (int j = first; j < end; ++j) {
        const auto offset = static_cast<std::size_t>(j) * cols;
        update_row(old + offset, dest + offset, cols, r);
    }
}

// Internal linkage keeps each translation unit's vectorization settings local.
template<class Row>
static void sweep(Field& field, Diffusion r, int steps, Row row)
{
    if (steps < 0)
        throw std::invalid_argument("steps must be nonnegative");
    for (int step = 0; step < steps; ++step) {
        const double* old = field.current();
        double* dest = field.next();
        for (int j = 1; j < field.rows() - 1; ++j) {
            const auto offset = static_cast<std::size_t>(j) * field.cols();
            row(old + offset, dest + offset, field.cols(), r);
        }
        field.swap_buffers();
    }
}

template<class Row>
static void wavefront(Field& f, Diffusion r, int steps, int depth, Row row)
{
    if (steps < 0 || depth < 1)
        throw std::invalid_argument("expected steps >= 0 and depth >= 1");

    const int cols = f.cols();
    const int last = f.rows() - 2;
    while (steps > 0) {
        const int count = std::min(depth, steps);
        double* const buffers[] = {f.exchange_data(), f.next()};

        // Wave w visits (time level k+1, row j) with j+k=w.
        // Increasing k computes row j+1 at level k before it is consumed,
        // and finishes the last read of row j before it is overwritten.
        for (long long w = 1; w <= static_cast<long long>(last) + count - 1; ++w) {
            const int first_k = static_cast<int>(std::max(0LL, w - last));
            const int end_k = static_cast<int>(std::min<long long>(count, w));
            for (int k = first_k; k < end_k; ++k) {
                const auto offset = static_cast<std::size_t>(w - k) * cols;
                row(buffers[k % 2] + offset, buffers[1 - k % 2] + offset, cols, r);
            }
        }
        if (count % 2)
            f.swap_buffers();
        steps -= count;
    }
}
}
