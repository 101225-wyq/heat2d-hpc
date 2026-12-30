#include "omp_sweep.hpp"

namespace heat2d {
int advance_omp(Field& f, Diffusion r, int steps)
{
    return detail::advance_omp_rows<update_row>(f, r, steps);
}

int advance_omp_local(Field& f, Diffusion r, int steps)
{
    return detail::advance_omp_local_rows<update_row>(f, r, steps);
}

#ifdef HEAT2D_OMP_SIMD
namespace detail {
int omp_simd(Field&, Diffusion, int);
int omp_simd_local(Field&, Diffusion, int);
}
#endif

OmpKernel select_omp(std::string_view name)
{
    if (name == "omp")
        return advance_omp;
    if (name == "local")
        return advance_omp_local;
#ifdef HEAT2D_OMP_SIMD
    if (name == "simd" || name == "simd_local") {
        if (!__builtin_cpu_supports("avx2"))
            throw std::runtime_error("OpenMP SIMD requires AVX2");
        return name == "simd" ? detail::omp_simd : detail::omp_simd_local;
    }
#endif
    throw std::invalid_argument("unknown or unavailable OpenMP kernel");
}
}
