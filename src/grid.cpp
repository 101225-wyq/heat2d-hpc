#include "heat2d/grid.hpp"
#include <stdexcept>

namespace heat2d {
std::size_t index(int i, int j, int cols, int rows)
{
    if (cols <= 0 || rows <= 0)
        throw std::invalid_argument("grid dimensions must be positive");

    // Check both axes before flattening to avoid wrapping into the next row.
    if (i < 0 || i >= cols || j < 0 || j >= rows)
        throw std::out_of_range("grid coordinate outside domain");

    return static_cast<std::size_t>(j) * cols + i;
}
}
