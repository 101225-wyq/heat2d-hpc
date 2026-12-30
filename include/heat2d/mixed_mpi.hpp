#pragma once
#include "heat2d/material.hpp"
#include <array>
#include <cstdint>
#include <memory>

namespace heat2d::distributed {
enum class MaterialPolicy { base, batch, compact, both, wall, reuse, wall_reuse };
// Optional local diagnostics, in seconds over all steps. Boundary is a
// subset of compute. CPU measures time scheduled in the compute section.
struct MaterialDiagnostics {
    bool reused=false;
    double boundary=0, cpu=0;
    double compare=0; // Root only, time inside material-array memcmp.
};
// Local steady-clock ns: halo start, compute start, compute end, check end.
// Last two stamps coincide on steps without an overflow reduction.
// Cross-rank timestamps are comparable only on a shared monotonic clock.
using MaterialTrace=std::vector<std::array<std::int64_t,4>>;

// Local share of a distributed, immutable explicit operator. Copies share
// coefficients, never the source arrays or a temperature field. No empty state.
class MaterialOperator {
public:
    MaterialOperator(const MaterialOperator&) noexcept = default;
    MaterialOperator& operator=(const MaterialOperator&) = delete;
private:
    friend class MixedSlab;
    struct Data;
    const std::shared_ptr<const Data> data_;
    explicit MaterialOperator(const std::shared_ptr<const Data>& data) : data_(data) {}
};

// Collective on MPI_COMM_WORLD. Dimensions include all physical boundaries.
// Every rank supplies the same geometry and advance arguments. Only rank 0
// supplies a global field. Scatter/gather transfer BOTH time layers.
class MixedSlab {
public:
    MixedSlab(int cols, int rows);
    ~MixedSlab();
    void scatter(const Field* root);
    void advance(int steps, double alpha, double k, double dt, double dx, double dy, Mixed bc);
    // Full coordinate axes are required on every rank. Fields remain distributed.
    void advance_nonuniform(int steps, double alpha, double k, double dt,
                            const RectilinearGrid& grid, const Mixed& bc,
                            NonuniformProfile* profile=nullptr);
    // Explicit Euler. Only rank zero supplies the global static material map.
    // reuse and wall_reuse retain one assembled operator. On a miss,
    // scatter owned nodes and exchange edge conductivities once. On a hit,
    // re-project the current field; initial temperatures and steps may change.
    // Profile setup includes both operations. wait measures argument agreement.
    void advance_material(int steps, double dt, const RectilinearGrid& grid,
                          const MaterialMap* root, const Mixed& bc, NonuniformProfile* profile=nullptr,
                          MaterialPolicy policy=MaterialPolicy::base, MaterialTrace* trace=nullptr,
                          MaterialDiagnostics* diagnostics=nullptr);
    // After scatter. Assemble compact interiors and walls once, without
    // changing temperatures. Rebuild explicitly for any change to dt, mesh,
    // boundary conditions, k, C or Q. Independent of the mutable-map cache.
    [[nodiscard]] MaterialOperator prepare_material(double dt, const RectilinearGrid& grid,
                                                     const MaterialMap* root, const Mixed& bc);
    // All ranks must use the same assembly (or a copy) on a slab of that
    // shape. The operator may outlive the original slab. No input rescan.
    void advance_material(int steps, const MaterialOperator& op, NonuniformProfile* profile=nullptr,
                          MaterialTrace* trace=nullptr, MaterialDiagnostics* diagnostics=nullptr);
    void gather(Field* root) const;

private:
    friend struct SlabAccess;
    struct Impl;
    std::unique_ptr<Impl> impl_;
    struct MaterialCache;
    std::unique_ptr<MaterialCache> material_cache_;
};
} // namespace heat2d::distributed
