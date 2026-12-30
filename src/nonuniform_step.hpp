#pragma once
#include "heat2d/nonuniform.hpp"
#include <optional>

namespace heat2d::detail {
double checked_coefficient(long double value);

struct AxisWeight {
    double minus=0, plus=0, cooling=0, ambient=0, source=0;
    std::optional<double> fixed;
    long double loss(double dt) const
    {
        // Sum the rounded weights used by the sweep.
        return static_cast<long double>(dt*minus)+dt*plus+dt*cooling;
    }
    void scale(double dt);
};

// Shared scalar update for separable and pointwise coefficients. The caller
// resolves fixed temperatures before this call and handles failure afterwards.
double nonuniform_update(const double* p, int stride, const AxisWeight& x, const AxisWeight& y,
                         bool& valid) noexcept;

// All backends use global row numbers for coefficients. Only the
// supplied pointers depend on whether the field contains ghost rows.
class NonuniformStep {
public:
    NonuniformStep(int cols, int rows, int steps, double alpha, double k, double dt,
                   const RectilinearGrid& grid, const Mixed& bc);
    void project(double* data, int first, int owned) const;
    // Return false on temperature overflow. Let the caller synchronize
    // workers before reporting it, never throw from inside a parallel loop.
    bool row(const double* old, double* out, int global_j) const noexcept;

private:
    int stride;
    std::vector<AxisWeight> x, y;
#ifdef HEAT2D_NONUNIFORM_PACKED
    std::vector<double> minus_x, plus_x;
#endif
};
} // namespace heat2d::detail
