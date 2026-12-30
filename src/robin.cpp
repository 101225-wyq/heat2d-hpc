#include "convection.hpp"
#include "wall_sweep.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace heat2d {
namespace detail {
double Cooling::operator()(double r, double temperature, double inner) const
{
    // At the monotonicity limit both weights are bounded by one.
    // Multiplying Bi by the temperature difference first can overflow.
    const double conduction = (2*r)*(inner-temperature);
    if (bi==0) return conduction;
    return conduction + ((2*r)*bi)*(ambient-temperature);
}

static Cooling wall(Convection face, double spacing, double k)
{
    if (!(std::isfinite(face.h) && face.h>=0 && std::isfinite(face.ambient)))
        throw std::invalid_argument("expected finite h >= 0 and finite ambient temperature");
    const long double bi = static_cast<long double>(face.h)*spacing/k;
    if (bi>std::numeric_limits<double>::max() || (face.h>0 && static_cast<double>(bi)==0))
        throw std::invalid_argument("unrepresentable cell Biot number");
    return {static_cast<double>(bi),face.ambient};
}

Walls prepare_convection(double alpha, double k, double dx, double dy, Robin bc)
{
    for (double p : {alpha,k,dx,dy})
        if (!std::isfinite(p) || p<=0)
            throw std::invalid_argument("expected positive finite alpha, k, dx and dy");

    Walls w{wall(bc.left,dx,k),wall(bc.right,dx,k),
            wall(bc.bottom,dy,k),wall(bc.top,dy,k),0};
    // The largest nonzero Bi on each axis can occur together at a free
    // Robin/Robin corner. If only one is positive, a free edge node suffices.
    const double bx = 1+std::max(w.left.bi,w.right.bi);
    const double by = 1+std::max(w.bottom.bi,w.top.bi);
    const double x = bx/(dx*dx), y = by/(dy*dy);
    w.limit = (0.5/alpha)/(x+y);
    if (!(x>0 && y>0 && w.limit>0 && std::isfinite(w.limit)))
        throw std::invalid_argument("unrepresentable Robin stability limit");
    // Round down if the actual floating-point stencil would exceed its bound.
    double step = alpha*w.limit;
    for (int correction=0; bx*(step/(dx*dx))+by*(step/(dy*dy))>0.5; ++correction) {
        if (correction==8) throw std::invalid_argument("insufficient precision for Robin limit");
        w.limit = std::nextafter(w.limit,0.0);
        step = alpha*w.limit;
    }
    if (!(step/(dx*dx)>0 && step/(dy*dy)>0))
        throw std::invalid_argument("unrepresentable diffusion numbers");
    return w;
}
}

double robin_dt_limit(double alpha, double k, double dx, double dy, Robin bc)
{
    return detail::prepare_convection(alpha,k,dx,dy,bc).limit;
}

void advance_robin(Field& field, int steps, double alpha, double k, double dt,
                   double dx, double dy, Robin bc)
{
    const auto w = detail::prepare_convection(alpha,k,dx,dy,bc);
    if (steps<0 || !(dt>0 && dt<=w.limit))
        throw std::invalid_argument("expected steps >= 0 and 0 < dt <= Robin monotonicity limit");
    const Diffusion rate(alpha,dt,dx,dy);
    detail::wall_sweep(field,steps,rate,w.left,w.right,w.bottom,w.top);
}
} // namespace heat2d
