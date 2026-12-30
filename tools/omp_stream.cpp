#include <omp.h>
#include <utility>

// A separate, size-matched one-read/one-write stream. With firstprivate
// pointers all workers can swap locally after each worksharing barrier.
int stream_passes(double* src, double* dst, int size, int steps)
{
    int team = 0;
    #pragma omp parallel default(none) shared(team) firstprivate(src, dst, size, steps)
    {
        #pragma omp master
        team = omp_get_num_threads();
        for (int k = 0; k < steps; ++k) {
            #pragma omp for simd schedule(static)
            for (int i = 0; i < size; ++i)
                dst[i] = src[i] + 1;
            std::swap(src, dst);
        }
    }
    return team;
}
