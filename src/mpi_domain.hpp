#pragma once
#include "heat2d/solver.hpp"
#include <mpi.h>
#include <stdexcept>
#include <vector>

namespace heat2d::distributed {
struct World {
    int rank, size;
};

// Scatterv and Gatherv count doubles, including both side boundary columns.
// The original solver leaves a fixed row at each end. Mixed walls own
// every row, including both physical endpoints.
enum class RowSet { interior, all };
struct Partition {
    std::vector<int> counts, offsets;
    int owned, up, down;

    Partition(World w, int cols, int ny, RowSet which = RowSet::interior)
        : counts(w.size), offsets(w.size)
    {
        if (w.size > ny)
            throw std::invalid_argument("more MPI ranks than interior rows");
        int first = which==RowSet::all ? 0 : 1;
        for (int p = 0; p < w.size; ++p) {
            const int rows = ny / w.size + (p < ny % w.size);
            counts[p] = rows * cols;
            offsets[p] = first * cols;
            first += rows;
        }
        owned = counts[w.rank] / cols;
        up = w.rank == 0 ? MPI_PROC_NULL : w.rank - 1;
        down = w.rank + 1 == w.size ? MPI_PROC_NULL : w.rank + 1;
    }
};

inline void scatter(World w, const Partition& part, const Field* reference, Field& initial)
{
    const int cols = initial.cols();
    MPI_Scatterv(reference ? reference->current() : nullptr, part.counts.data(),
                 part.offsets.data(), MPI_DOUBLE, initial.exchange_data() + cols,
                 part.counts[w.rank], MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

inline void gather(World w, const Partition& part, const Field& f, Field* gathered)
{
    const int cols = f.cols();
    MPI_Gatherv(f.current() + cols, part.counts[w.rank], MPI_DOUBLE,
                gathered ? gathered->exchange_data() : nullptr, part.counts.data(),
                part.offsets.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

inline void exchange(double* u, int cols, const Partition& part)
{
    const auto last = static_cast<std::size_t>(part.owned) * cols;
    // Send first row upward, then last row downward. Even a one-row
    // partition has distinct receive buffers for its two neighbours.
    MPI_Sendrecv(u + cols, cols, MPI_DOUBLE, part.up, 0,
                 u + last + cols, cols, MPI_DOUBLE, part.down, 0,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    MPI_Sendrecv(u + last, cols, MPI_DOUBLE, part.down, 1,
                 u, cols, MPI_DOUBLE, part.up, 1,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}

inline void exchange(Field& f, const Partition& part)
{
    exchange(f.exchange_data(), f.cols(), part);
}

using LocalStep = void (*)(Field&, Diffusion, int);

struct Phases {
    double exchange_s = 0;
    double compute_s = 0;
};

// Keep clock reads out of uninstrumented strong-scaling trials.
template<bool profile = false>
Phases advance_local(Field& f, const Partition& part, Diffusion r, int steps, LocalStep kernel)
{
    Phases times;
    for (int step = 0; step < steps; ++step) {
        double t0 = 0, t1 = 0;
        if constexpr (profile)
            t0 = MPI_Wtime();
        exchange(f, part);
        if constexpr (profile)
            t1 = MPI_Wtime();
        // One time layer only. A second step needs fresh halo values.
        kernel(f, r, 1);
        if constexpr (profile) {
            const double t2 = MPI_Wtime();
            times.exchange_s += t1 - t0;
            times.compute_s += t2 - t1;
        }
    }
    return times;
}
}
