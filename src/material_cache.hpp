#pragma once
#include "heat2d/mixed_mpi.hpp"
#include "material_step.hpp"

namespace heat2d::distributed {
// A slab owns exactly one distributed entry. Only rank zero keeps the
// comparison key. No borrowed pointer outlives the advance call.
struct MixedSlab::MaterialCache {
    std::vector<detail::MaterialRow> rows;
    std::optional<RectilinearGrid> grid;
    MaterialMap map;
    Mixed bc;
    double dt=0;
    bool wall=false;

    bool matches(const RectilinearGrid&, const MaterialMap&, const Mixed&, double, bool, double* compare) const;
};
} // namespace heat2d::distributed
