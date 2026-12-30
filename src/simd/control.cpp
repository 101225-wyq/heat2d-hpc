#include "../sweep.hpp"

// Same row and time loop as the original kernel. CMake compiles this source
// twice, disabling vectorization or enabling automatic AVX2 vectorization.
namespace heat2d::detail {
#ifdef HEAT2D_SCALAR_CONTROL
void scalar(Field& f, Diffusion r, int steps)
#else
void auto256(Field& f, Diffusion r, int steps)
#endif
{
    sweep(f, r, steps, update_row);
}

#ifndef HEAT2D_SCALAR_CONTROL
void auto256_rows(Field& f, Diffusion r, int first, int end)
{
    update_range(f, r, first, end);
}

void auto256_blocked8(Field& f, Diffusion r, int steps)
{
    wavefront(f, r, steps, 8, update_row);
}
#endif
}
