#pragma once

#include "heat2d/solver.hpp"
#include <cmath>
#include <stdexcept>

namespace heat2d {
// nx, ny count only interior nodes. All timings use the same initial field.
inline void check_size(int nx, int ny)
{
    if (nx < 1 || ny < 1 || nx > 8192 || ny > 8192)
        throw std::invalid_argument("expected 1..8192 interior points per axis");
}

inline Field experiment_field(int nx, int ny)
{
    check_size(nx, ny);
    Field f(nx + 2, ny + 2);
    const double pi = std::acos(-1.0);
    for (int j = 1; j <= ny; ++j) {
        const double y = static_cast<double>(j) / (ny + 1);
        for (int i = 1; i <= nx; ++i) {
            const double x = static_cast<double>(i) / (nx + 1);
            f.set_inside(i, j, (1 + x + 0.5 * y) * std::sin(pi * x) * std::sin(pi * y));
        }
    }
    return f;
}

inline Diffusion experiment_rate(int nx, int ny)
{
    check_size(nx, ny);
    const double dx = 1.0 / (nx + 1), dy = 1.0 / (ny + 1);
    const double dt = 0.25 / (1 / (dx * dx) + 1 / (dy * dy));
    return Diffusion(1, dt, dx, dy);
}
}
