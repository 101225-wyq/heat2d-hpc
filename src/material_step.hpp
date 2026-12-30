#pragma once
#include "material_detail.hpp"
#include "nonuniform_step.hpp"

namespace heat2d::detail {
// Each row owns its coefficients. Its material neighbours are needed only
// during assembly. Global j distinguishes physical walls from a slab cut.
class MaterialRow {
    struct Node {
        AxisWeight x, y;
        std::optional<double> fixed() const { return x.fixed ? x.fixed : y.fixed; }
    };
    // With compact interiors, cells stores the two wall nodes and the
    // remaining weights are five contiguous arrays in a single allocation.
    std::vector<Node> cells;
    std::vector<double> packed;
    // Nonzero only on optimized global y walls (+cols bottom, -cols top).
    int inward=0;
public:
    // No row allocation for a stability-limit query (dt == 0).
    double prepare(const RectilinearGrid& grid, const Mixed& bc, int j,
                   const Material* row, double dt, bool compact=false, bool wall=false);
    void project(double* values) const noexcept;
    bool update(const double* old, double* out) const noexcept;
};

void validate_nodes(const Material* nodes, std::size_t count);
} // namespace heat2d::detail
