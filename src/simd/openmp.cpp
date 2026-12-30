#include "../omp_sweep.hpp"

namespace heat2d::detail {
namespace {
void simd_row(const double* old, double* dest, int cols, Diffusion r)
{
    // Adjacent lanes read a common immutable input and write distinct points.
    #pragma omp simd
    for (int i = 1; i < cols - 1; ++i)
        dest[i] = stencil(old + i, cols, r);
}
}

int omp_simd(Field& f, Diffusion r, int steps)
{
    return advance_omp_rows<simd_row>(f, r, steps);
}

int omp_simd_local(Field& f, Diffusion r, int steps)
{
    return advance_omp_local_rows<simd_row>(f, r, steps);
}
}
