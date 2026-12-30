#pragma once
#include "heat2d/field.hpp"

namespace heat2d {
// Positive heat flux points out of the solid: -k dT/dn = h (T - ambient).
struct Convection {
    double h = 0;       // Nonnegative heat transfer coefficient, zero insulates.
    double ambient = 0;
};

struct Robin {
    Convection left, right, bottom, top; // bottom is j=0
};

// Sufficient monotonicity bound for the explicit nodal scheme, including corners.
double robin_dt_limit(double alpha, double k, double dx, double dy, Robin bc);

// dx,dy are node spacings. alpha is diffusivity, k is conductivity.
// Throws std::invalid_argument before updating either buffer on bad parameters.
void advance_robin(Field& field, int steps, double alpha, double k, double dt,
                   double dx, double dy, Robin bc);
} // namespace heat2d
