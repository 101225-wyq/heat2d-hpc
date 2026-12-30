#pragma once
#include "mpi_halo.hpp"
#include "sweep.hpp"
#ifdef HEAT2D_MPI_SIMD
#include "heat2d/simd.hpp"
#endif
#include <string_view>

namespace heat2d::detail {
#ifdef HEAT2D_MPI_SIMD
void auto256_rows(Field&, Diffusion, int, int);
#endif
}

namespace heat2d::distributed {
enum class Exchange { blocking, immediate, split, overlap };

inline Exchange parse_exchange(std::string_view name)
{
    if (name == "blocking") return Exchange::blocking;
    if (name == "immediate") return Exchange::immediate;
    if (name == "split") return Exchange::split;
    if (name == "overlap") return Exchange::overlap;
    throw std::invalid_argument("expected blocking, immediate, split or overlap");
}

struct Scheme {
    Exchange mode;
    LocalStep full;
    void (*range)(Field&, Diffusion, int, int);
};

inline Scheme scheme(Exchange mode, bool simd)
{
    if (!simd)
        return {mode, advance, detail::update_range};
#ifdef HEAT2D_MPI_SIMD
    // select_kernel checks CPU support before either AVX2 function is used.
    return {mode, select_kernel("auto256"), detail::auto256_rows};
#else
    throw std::invalid_argument("rebuild with HEAT2D_SIMD=ON");
#endif
}

struct Breakdown {
    double post_s = 0;
    double wait_s = 0; // Includes the entire pair of Sendrecv calls when blocking.
    double compute_s = 0;
};

// The split control uses the same order as overlap, but waits before any work.
// No per-step MPI_Wtime calls in the uninstrumented specialization.
template<Exchange mode, bool profile>
Breakdown nonblocking(Field& f, const Partition& part, Diffusion r, int steps, Scheme op)
{
    static_assert(mode != Exchange::blocking);
    Breakdown times;
    for (int step = 0; step < steps; ++step) {
        Requests req;
        double t0 = 0, t1 = 0, t2 = 0, t3 = 0;
        if constexpr (profile) t0 = MPI_Wtime();
        post_halos(f.exchange_data(), f.cols(), part, req);
        if constexpr (profile) t1 = MPI_Wtime();
        if constexpr (mode == Exchange::overlap) {
            // Old owned rows are read-only. No halo is touched by this range.
            if (part.owned > 2)
                op.range(f, r, 2, part.owned);
        }
        if constexpr (profile) t2 = MPI_Wtime();
        MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
        if constexpr (profile) t3 = MPI_Wtime();
        if constexpr (mode == Exchange::immediate) {
            op.full(f, r, 1);
        } else {
            if constexpr (mode == Exchange::split) {
                if (part.owned > 2)
                    op.range(f, r, 2, part.owned);
            }
            op.range(f, r, 1, 2);
            if (part.owned > 1)
                op.range(f, r, part.owned, part.owned+1);
            f.swap_buffers();
        }
        if constexpr (profile) {
            const double t4 = MPI_Wtime();
            times.post_s += t1 - t0;
            times.wait_s += t3 - t2;
            times.compute_s += t4 - t3;
            if constexpr (mode == Exchange::overlap)
                if (part.owned > 2)
                    times.compute_s += t2 - t1;
        }
    }
    return times;
}

template<bool profile = false>
Breakdown advance_partition(Field& f, const Partition& part, Diffusion r, int steps, Scheme op)
{
    if (steps < 0)
        throw std::invalid_argument("steps must be nonnegative");
    switch (op.mode) {
    case Exchange::blocking: {
        const auto t = advance_local<profile>(f, part, r, steps, op.full);
        return {0, t.exchange_s, t.compute_s};
    }
    case Exchange::immediate:
        return nonblocking<Exchange::immediate, profile>(f, part, r, steps, op);
    case Exchange::split:
        return nonblocking<Exchange::split, profile>(f, part, r, steps, op);
    case Exchange::overlap:
        return nonblocking<Exchange::overlap, profile>(f, part, r, steps, op);
    }
    throw std::invalid_argument("invalid exchange mode");
}
}
