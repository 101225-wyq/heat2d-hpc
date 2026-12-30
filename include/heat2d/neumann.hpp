#pragma once
#include "heat2d/field.hpp"

namespace heat2d {
// Constant OUTWARD derivatives dT/dn, not heat fluxes. j=0 is the bottom.
struct Neumann {
    double left=0, right=0, bottom=0, top=0;
};

// Node-centered grid. Both the boundary and interior are unknowns.
// Use one set of spacings for the diffusion numbers and the ghost values.
void advance_neumann(Field& field, int steps, double alpha, double dt,
                     double dx, double dy, Neumann gradient = {});
} // namespace heat2d
