#pragma once
#include "heat2d/robin.hpp"
#include <variant>

namespace heat2d {
struct NormalGradient { double g = 0; }; // OUTWARD derivative, q_out = -k*g.
struct Dirichlet { double temperature = 0; };
using Boundary = std::variant<NormalGradient,Dirichlet,Convection>;

struct Mixed {
    Boundary left{}, right{}, bottom{}, top{}; // j=0 is bottom. Defaults insulate.
};

// Monotonicity limit on free nodes. Adjacent prescribed values must agree.
double mixed_dt_limit(double alpha, double k, double dx, double dy, Mixed bc);

// Validate before writing. Project the current layer even for zero steps.
// A fixed corner never evolves. Other corners receive both face contributions.
void advance_mixed(Field& field, int steps, double alpha, double k, double dt,
                   double dx, double dy, Mixed bc);
} // namespace heat2d
