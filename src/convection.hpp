#pragma once
#include "heat2d/robin.hpp"

namespace heat2d::detail {
// Shared by pure Robin and mixed walls. Pass h=0 for every non-Robin face.
struct Cooling {
    double bi, ambient;
    double operator()(double r, double temperature, double inner) const;
};

struct Walls {
    Cooling left, right, bottom, top;
    double limit;
};

Walls prepare_convection(double alpha, double k, double dx, double dy, Robin bc);
} // namespace heat2d::detail
