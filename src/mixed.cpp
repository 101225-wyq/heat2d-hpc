#include "heat2d/mixed.hpp"
#include "mixed_step.hpp"
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace heat2d {
namespace {
// Decode the variant once per face, outside the time loop.
struct Face {
    std::optional<double> fixed;
    double shift = 0; // spacing * outward derivative
    Convection fluid{};
};

Face decode(const Boundary& side, double spacing)
{
    Face f;
    if (auto d = std::get_if<Dirichlet>(&side)) {
        if (!std::isfinite(d->temperature))
            throw std::invalid_argument("non-finite Dirichlet temperature");
        f.fixed = d->temperature;
    } else if (auto n = std::get_if<NormalGradient>(&side)) {
        f.shift = spacing*n->g;
        if (!std::isfinite(f.shift))
            throw std::invalid_argument("invalid normal gradient");
    } else {
        f.fluid = std::get<Convection>(side);
    }
    return f;
}

struct Setup {
    Face l, r, b, t;
    detail::Walls walls;

    Setup(double alpha, double k, double dx, double dy, const Mixed& bc)
        : l(decode(bc.left,dx)), r(decode(bc.right,dx)),
          b(decode(bc.bottom,dy)), t(decode(bc.top,dy)),
          walls(detail::prepare_convection(alpha,k,dx,dy,{l.fluid,r.fluid,b.fluid,t.fluid}))
    {
        for (const Face* x : {&l,&r})
            for (const Face* y : {&b,&t})
                if (x->fixed && y->fixed && *x->fixed != *y->fixed)
                    throw std::invalid_argument("conflicting Dirichlet values at a corner");
    }
};
} // namespace

void detail::MixedStep::project(double* data, int cols, int first, int owned, int rows) const
{
    if (fixed.bottom && first==0)
        std::fill_n(data,cols,bottom);
    if (fixed.top && first+owned==rows)
        std::fill_n(data+static_cast<std::size_t>(owned-1)*cols,cols,top);
    if (fixed.left || fixed.right) {
        for (int j=0; j<owned; ++j) {
            double* dest = data+static_cast<std::size_t>(j)*cols;
            if (fixed.left) dest[0] = left;
            if (fixed.right) dest[cols-1] = right;
        }
    }
}

double mixed_dt_limit(double alpha, double k, double dx, double dy, Mixed bc)
{
    return Setup(alpha,k,dx,dy,bc).walls.limit;
}

detail::MixedStep detail::mixed_step(int steps, double alpha, double k, double dt,
                                     double dx, double dy, const Mixed& bc)
{
    const Setup s(alpha,k,dx,dy,bc);
    if (steps<0 || !(dt>0 && dt<=s.walls.limit))
        throw std::invalid_argument("expected steps >= 0 and 0 < dt <= mixed monotonicity limit");
    const auto& w = s.walls;
    return {Diffusion(alpha,dt,dx,dy),
            {w.left,s.l.shift},{w.right,s.r.shift},{w.bottom,s.b.shift},{w.top,s.t.shift},
            {s.l.fixed.has_value(),s.r.fixed.has_value(),s.b.fixed.has_value(),s.t.fixed.has_value()},
            s.l.fixed.value_or(0),s.r.fixed.value_or(0),s.b.fixed.value_or(0),s.t.fixed.value_or(0)};
}

void advance_mixed(Field& field, int steps, double alpha, double k, double dt,
                   double dx, double dy, Mixed bc)
{
    const auto kernel = detail::mixed_step(steps,alpha,k,dt,dx,dy,bc);
    kernel.project(field.exchange_data(),field.cols(),0,field.rows(),field.rows());
    detail::wall_sweep(field,steps,kernel.rate,kernel.l,kernel.r,kernel.b,kernel.t,kernel.fixed);
}
} // namespace heat2d
