#pragma once
#include "heat2d/solver.hpp"
#include <string_view>

namespace heat2d {
using OmpKernel = int (*)(Field&, Diffusion, int);
OmpKernel select_omp(std::string_view name);

// Returns the actual team size for regression checks and benchmark metadata.
int advance_omp(Field& f, Diffusion r, int steps);
int advance_omp_local(Field& f, Diffusion r, int steps);
}
