#include "heat2d/neumann.hpp"
#include "wall_sweep.hpp"
#include <cmath>
#include <stdexcept>

namespace heat2d {
void advance_neumann(Field& field, int steps, double alpha, double dt,
                     double dx, double dy, Neumann gradient)
{
    const Diffusion rate(alpha,dt,dx,dy);
    if (steps<0) throw std::invalid_argument("steps must be nonnegative");
    const double left = dx*gradient.left, right = dx*gradient.right;
    const double bottom = dy*gradient.bottom, top = dy*gradient.top;
    for (double v : {left,right,bottom,top})
        if (!std::isfinite(v)) throw std::invalid_argument("invalid Neumann gradient");

    const auto fixed = [](double value) {
        return [value](double r, double wall, double inner) {
            return r*(2*(inner-wall+value));
        };
    };
    detail::wall_sweep(field,steps,rate,fixed(left),fixed(right),fixed(bottom),fixed(top));
}
} // namespace heat2d
