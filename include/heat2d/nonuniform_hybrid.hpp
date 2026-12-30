#pragma once
#include "heat2d/mixed_mpi.hpp"

namespace heat2d::distributed {
// Rank-local seconds. primary.wait covers parameter agreement. barrier only
// measures the primary thread. Team averages overlap the primary's MPI calls.
struct NonuniformHybridProfile {
    NonuniformProfile primary;
    double barrier=0, team_compute=0, team_wait=0;
};

// Collective on MPI_COMM_WORLD. Call from the MPI initialization thread
// outside a parallel region with at least MPI_THREAD_FUNNELED support.
// All ranks must request the same positive team size, including the caller.
void advance_nonuniform_hybrid(MixedSlab& slab, int steps, double alpha, double k, double dt,
                               const RectilinearGrid& grid, const Mixed& bc, int threads,
                               NonuniformHybridProfile* profile=nullptr);
} // namespace heat2d::distributed
