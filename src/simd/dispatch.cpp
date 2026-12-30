#include "heat2d/simd.hpp"
#include <stdexcept>

namespace heat2d {
namespace detail {
void scalar(Field&, Diffusion, int);
void auto256(Field&, Diffusion, int);
void auto256_blocked8(Field&, Diffusion, int);
void avx2(Field&, Diffusion, int);
void avx2_blocked8(Field&, Diffusion, int);
}

Kernel select_kernel(std::string_view name)
{
    if (name == "baseline")
        return advance;
    if (name == "scalar")
        return detail::scalar;
    if (name == "blocked8")
        return [](Field& f, Diffusion r, int steps) { advance_blocked(f, r, steps, 8); };
    if (name != "auto256" && name != "auto256_blocked8" && name != "avx2" && name != "avx2_blocked8")
        throw std::invalid_argument("unknown kernel");
    if (!__builtin_cpu_supports("avx2"))
        throw std::runtime_error("kernel requires AVX2");
    if (name == "auto256_blocked8")
        return detail::auto256_blocked8;
    if (name == "auto256")
        return detail::auto256;
    return name == "avx2" ? detail::avx2 : detail::avx2_blocked8;
}
}
