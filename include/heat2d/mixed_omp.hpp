#pragma once
#include "heat2d/mixed.hpp"

namespace heat2d {
// Same projection and two-buffer semantics as advance_mixed.
// Returns the number of threads actually used, including zero-step calls.
int advance_mixed_omp(Field& field, int steps, double alpha, double k, double dt,
                      double dx, double dy, Mixed bc);
} // namespace heat2d
