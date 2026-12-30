#pragma once
#include "heat2d/field.hpp"

namespace heat2d {
struct Diffusion {
    Diffusion(double alpha, double dt, double dx, double dy);
    const double rx, ry;
};

// The same arithmetic is used for rows, columns and parallel subdomains.
inline double stencil(const double* u, int stride, Diffusion r)
{
    return u[0] + r.rx * (u[-1] - 2 * u[0] + u[1])
                + r.ry * (u[-stride] - 2 * u[0] + u[stride]);
}

inline void update_row(const double* old_row, double* new_row, int cols, Diffusion r)
{
    for (int i = 1; i < cols - 1; ++i)
        new_row[i] = stencil(old_row + i, cols, r);
}

void advance(Field& field, Diffusion r, int steps);
// Serial wavefront. Valid for fixed zero boundaries; no MPI halo refresh.
void advance_blocked(Field& field, Diffusion r, int steps, int depth);
double max_difference(const Field& a, const Field& b);
}
