#pragma once
#include "heat2d/nonuniform.hpp"

namespace heat2d {
// Optional instrumentation. ready runs once after setup, step after each
// accepted buffer swap (one-based step number). The caller owns the context.
struct AdvanceProbe {
    void* context=nullptr;
    void (*ready)(void*)=nullptr;
    void (*step)(void*,const Field&,int)=nullptr;
};

// Static isotropic properties of a nodal control volume. Sources are
// volumetric, positive for heating. Adjacent volumes meet at the midpoint.
struct Material {
    double conductivity;  // k [W/(m K)]
    double capacity;      // volumetric heat capacity [J/(m^3 K)]
    double source=0;      // q [W/m^3]
};

using MaterialMap=std::vector<Material>; // j * grid.x.size() + i, including walls

// Sufficient monotonicity bound for explicit Euler on all free nodes.
double material_dt_limit(const RectilinearGrid& grid, const MaterialMap& materials,
                         const Mixed& bc);

// Validate before projecting fixed walls. On overflow, current() remains
// the last successful state. The scratch buffer may be partially written.
void advance_material(Field& field, int steps, double dt, const RectilinearGrid& grid,
                      const MaterialMap& materials, const Mixed& bc,
                      const AdvanceProbe* probe=nullptr);
} // namespace heat2d
