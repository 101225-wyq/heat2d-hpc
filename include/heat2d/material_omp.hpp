#pragma once
#include "heat2d/material.hpp"

namespace heat2d {
// Same projection, monotonicity bound and buffers as advance_material.
// Returns the actual team size. Profile times exclude the caller's I/O.
int advance_material_omp(Field& field, int steps, double dt, const RectilinearGrid& grid,
                         const MaterialMap& map, const Mixed& bc, NonuniformProfile* profile=nullptr);
} // namespace heat2d
