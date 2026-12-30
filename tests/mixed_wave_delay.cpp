// Test executable only. Invoke with profile_first=1 and one 96-step direct
// case after an 8-step warmup. Delay the primary AFTER both sends complete.
// The next step cannot start on that rank until its peer sees the barrier.
#include <mpi.h>
#include <chrono>

extern "C" int MPI_Waitall(int count, MPI_Request* requests, MPI_Status* status)
{
    static int calls=0;
    const int result=PMPI_Waitall(count,requests,status);
    if (count==2 && (++calls==2*(8+24) || calls==2*(8+64))) {
        int rank=0;
        PMPI_Comm_rank(MPI_COMM_WORLD,&rank);
        if (rank==(calls==2*(8+24) ? 0 : 3)) {
            using namespace std::chrono;
            const auto until=steady_clock::now()+microseconds(120);
            while (steady_clock::now()<until) {}
        }
    }
    return result;
}
