#include "heat2d/field.hpp"
#include "heat2d/grid.hpp"
#include <cmath>
#include <stdexcept>

namespace heat2d {
Field::Field(int cols, int rows) : cols_(cols), rows_(rows)
{
    if (cols < 3 || rows < 3)
        throw std::invalid_argument("need at least 3x3 nodes including boundaries");
    if (current_.max_size() / cols < static_cast<std::size_t>(rows))
        throw std::length_error("field too large");
    const auto count = static_cast<std::size_t>(rows) * cols;
    current_.resize(count);
    next_.resize(count);
}

double Field::at(int i, int j) const
{
    return current_[index(i, j, cols_, rows_)];
}

void Field::set_inside(int i, int j, double value)
{
    if (i <= 0 || i >= cols_ - 1 || j <= 0 || j >= rows_ - 1)
        throw std::out_of_range("expected an interior node");
    if (!std::isfinite(value))
        throw std::invalid_argument("temperature must be finite");
    current_[index(i, j, cols_, rows_)] = value;
}
}
