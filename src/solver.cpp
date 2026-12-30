#include "sweep.hpp"
#include "heat2d/solver.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace heat2d {
namespace {
double coefficient(double alpha, double dt, double h)
{
    if (!(alpha > 0 && dt > 0 && h > 0))
        throw std::invalid_argument("alpha, dt and grid spacing must be positive");
    const double value = alpha * dt / (h * h);
    if (!(value > 0 && std::isfinite(value)))
        throw std::invalid_argument("invalid diffusion number");
    return value;
}
}

Diffusion::Diffusion(double alpha, double dt, double dx, double dy)
    : rx(coefficient(alpha, dt, dx)), ry(coefficient(alpha, dt, dy))
{
    if (rx + ry > 0.5)
        throw std::invalid_argument("unstable time step: rx + ry exceeds 0.5");
}

void advance(Field& field, Diffusion r, int steps)
{
    detail::sweep(field, r, steps, update_row);
}

double max_difference(const Field& a, const Field& b)
{
    if (a.cols() != b.cols() || a.rows() != b.rows())
        throw std::invalid_argument("field sizes differ");
    double error = 0;
    const auto size = static_cast<std::size_t>(a.cols()) * a.rows();
    for (std::size_t k = 0; k < size; ++k) {
        const double delta = std::abs(a.current()[k] - b.current()[k]);
        if (!std::isfinite(delta))
            throw std::runtime_error("non-finite field difference");
        error = std::max(error, delta);
    }
    return error;
}
}
