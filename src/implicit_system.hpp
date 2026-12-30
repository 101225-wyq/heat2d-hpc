#pragma once
#include "heat2d/implicit.hpp"
#include <utility>

namespace heat2d::detail {
// Only free nodes appear in this symmetric matrix. Each row has 1..5 entries.
struct ImplicitSystem {
    std::vector<std::size_t> offsets{0}, columns, nodes;
    std::vector<double> values, diagonal, mass, forcing;
    std::vector<std::pair<std::size_t,double>> fixed;
};

ImplicitSystem assemble_implicit(const RectilinearGrid& grid, const MaterialMap& materials,
                                 const Mixed& bc, double dt);
} // namespace heat2d::detail
