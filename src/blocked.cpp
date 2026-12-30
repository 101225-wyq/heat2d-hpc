#include "sweep.hpp"

namespace heat2d {
void advance_blocked(Field& f, Diffusion r, int steps, int depth)
{
    detail::wavefront(f, r, steps, depth, update_row);
}
}
