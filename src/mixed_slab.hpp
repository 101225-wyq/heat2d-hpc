#pragma once
#include "heat2d/mixed_mpi.hpp"
#include "mixed_step.hpp"

namespace heat2d::distributed {
struct Partition;

// Borrowed for one advance call. Scatter and gather stay in MixedSlab.
struct SlabUpdate {
    Field& local;
    const Partition& part;
    int first, cols, rows, ranks;
    detail::MixedStep kernel;
};

struct NonuniformRows {
    Field& local;
    const Partition& part;
    int first, cols, rows, ranks;
};

struct SlabAccess {
    static NonuniformRows prepared(MixedSlab& slab, int steps, int cols, int rows, std::uint64_t id);
    static NonuniformRows nonuniform(MixedSlab& slab, int steps, double alpha, double k, double dt,
                                      const RectilinearGrid& grid, const Mixed& bc, int threads, int mode);
    static SlabUpdate prepare(MixedSlab& slab, int steps, double alpha, double k, double dt,
                              double dx, double dy, const Mixed& bc, int threads, int mode=0,
                              int poll_rows=0, bool compact_walls=false);
};
} // namespace heat2d::distributed
