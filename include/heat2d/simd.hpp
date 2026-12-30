#pragma once
#include "heat2d/solver.hpp"
#include <string_view>

namespace heat2d {
using Kernel = void (*)(Field&, Diffusion, int);
inline constexpr std::string_view variants[] = {
    "scalar", "baseline", "auto256", "avx2", "blocked8", "avx2_blocked8", "auto256_blocked8"
};

// Resolve once, outside the time loop. Reject unsupported instructions.
Kernel select_kernel(std::string_view name);
}
