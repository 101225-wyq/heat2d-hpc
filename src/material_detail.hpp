#pragma once
#include "heat2d/material.hpp"

namespace heat2d::detail {
void validate_materials(const RectilinearGrid& grid, const MaterialMap& materials);
long double harmonic(double a, double b);
} // namespace heat2d::detail
