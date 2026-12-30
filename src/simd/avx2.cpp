#include "../sweep.hpp"
#include <immintrin.h>

namespace heat2d::detail {
namespace {
inline void vector_row(const double* old, double* dest, int cols, Diffusion r)
{
    const __m256d rx = _mm256_set1_pd(r.rx);
    const __m256d ry = _mm256_set1_pd(r.ry);
    int i = 1;
    // Last lane i+3 must be interior; its right neighbour may be the edge.
    for (; i <= cols - 5; i += 4) {
        const double* u = old + i;
        const __m256d c = _mm256_loadu_pd(u);
        const __m256d twice = _mm256_add_pd(c, c);
        const __m256d dx = _mm256_add_pd(_mm256_sub_pd(_mm256_loadu_pd(u - 1), twice),
                                         _mm256_loadu_pd(u + 1));
        const __m256d dy = _mm256_add_pd(_mm256_sub_pd(_mm256_loadu_pd(u - cols), twice),
                                         _mm256_loadu_pd(u + cols));
        const __m256d x = _mm256_add_pd(c, _mm256_mul_pd(rx, dx));
        _mm256_storeu_pd(dest + i, _mm256_add_pd(x, _mm256_mul_pd(ry, dy)));
    }
    for (; i < cols - 1; ++i)
        dest[i] = stencil(old + i, cols, r);
}
}

void avx2(Field& f, Diffusion r, int steps)
{
    sweep(f, r, steps, vector_row);
}

void avx2_blocked8(Field& f, Diffusion r, int steps)
{
    wavefront(f, r, steps, 8, vector_row);
}
}
