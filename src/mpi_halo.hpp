#pragma once
#include "mpi_domain.hpp"
#include <array>

namespace heat2d::distributed {
// Both receives target ghosts. Even with a single owned row, the two
// read-only sends may share it. Finish every request before reusing u.
using Requests = std::array<MPI_Request, 4>;

struct NoPostTrace {
    void operator()(int) const {}
};

// Receive slots are directional. Send slots are chronological and
// always retired together. The observer is compiled out in normal runs.
template<class Trace=NoPostTrace>
inline void post_halos(double* u, int cols, const Partition& part, Requests& req,
                       bool down_first=false, Trace trace={})
{
    const auto last = static_cast<std::size_t>(part.owned) * cols;
    MPI_Irecv(u + last + cols, cols, MPI_DOUBLE, part.down, 0, MPI_COMM_WORLD, &req[0]);
    MPI_Irecv(u, cols, MPI_DOUBLE, part.up, 1, MPI_COMM_WORLD, &req[1]);
    trace(0);
    if (down_first) {
        MPI_Isend(u + last, cols, MPI_DOUBLE, part.down, 1, MPI_COMM_WORLD, &req[2]);
        trace(1);
        MPI_Isend(u + cols, cols, MPI_DOUBLE, part.up, 0, MPI_COMM_WORLD, &req[3]);
    } else {
        MPI_Isend(u + cols, cols, MPI_DOUBLE, part.up, 0, MPI_COMM_WORLD, &req[2]);
        trace(1);
        MPI_Isend(u + last, cols, MPI_DOUBLE, part.down, 1, MPI_COMM_WORLD, &req[3]);
    }
}
} // namespace heat2d::distributed
