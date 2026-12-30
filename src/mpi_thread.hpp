#pragma once
#include <mpi.h>
#include <omp.h>

namespace heat2d::distributed {
// Call from the initial thread before creating the first OpenMP team.
inline bool init_funneled(int* argc, char*** argv)
{
    int provided = MPI_THREAD_SINGLE;
    if (MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided) != MPI_SUCCESS)
        return false;
    int supported = provided >= MPI_THREAD_FUNNELED;
    MPI_Allreduce(MPI_IN_PLACE, &supported, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (!supported) {
        MPI_Finalize();
        return false;
    }
    omp_set_dynamic(0);
    return true;
}
} // namespace heat2d::distributed
