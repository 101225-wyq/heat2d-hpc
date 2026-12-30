#pragma once
#include "heat2d/nonuniform.hpp"

namespace heat2d {
// Same two time layers and projection as advance_nonuniform.
// Returns the actual team size, including for zero steps.
int advance_nonuniform_omp(Field& field, int steps, double alpha, double k, double dt,
                           const RectilinearGrid& grid, const Mixed& bc,
                           NonuniformProfile* profile=nullptr);
} // namespace heat2d
