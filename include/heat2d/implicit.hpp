#pragma once
#include "heat2d/material.hpp"
#include <cstddef>
#include <vector>

namespace heat2d {
// Fixed SPD actions for PCG. Multiplicative line sweeps must be symmetric.
enum class Preconditioner {
    none, jacobi, line_x, line_y, line_add, line_xyx, line_yxy, block_xy, block_auto, block_var, adaptive, adaptive_v1,
    sweep_cost, sweep_geometry, sweep_transient
};

struct ImplicitStep {
    int iterations;
    double relative_residual;  // recomputed from b - A*x
};

struct ResidualSample {
    int step, iteration;
    double relative;  // true norm of b-A*x, diagnostic runs only
};

struct ImplicitOptions {
    double relative_tolerance=1e-12;
    int max_iterations=2000;  // per time step
    Preconditioner preconditioner=Preconditioner::jacobi;
    const AdvanceProbe* probe=nullptr;
    std::vector<ImplicitStep>* history=nullptr;  // replaced per call; accepted steps only
    std::vector<ResidualSample>* trace=nullptr;  // costly, recomputes every nonzero-RHS iterate
};

struct ImplicitReport {
    std::size_t unknowns=0, nonzeros=0;
    long long iterations=0;
    int max_iterations=0;
    double max_relative_residual=0;
    // Adaptive policies resolve once. Fixed choices skip profiling and leave counts/times zero.
    Preconditioner chosen=Preconditioner::jacobi;
    std::size_t strong_x=0, strong_y=0, run_x=0, run_y=0;
    std::size_t sweep_x=0, sweep_y=0;  // longest run at the 8x sweep threshold
    long long selection_ns=0;  // cuts + decision, already included in setup
    long long decision_ns=0;   // subset after cut weights are available
    // XYX / YXY, zero unless a cost policy compares the two symmetric sweeps.
    double predicted_iter_ratio=0, predicted_cost_ratio=0;
    bool geometry_used=false;  // inside the calibrated single-chain region
    bool transient_used=false;
    double x_energy_share=0;  // initial fraction of edge energy along x, if used
};

// Serial backward Euler with static properties and boundaries. Prescribed
// temperatures are projected even for zero steps. A failed linear solve
// throws without committing that step to either layer.
ImplicitReport advance_implicit(Field& field, int steps, double dt, const RectilinearGrid& grid,
                                const MaterialMap& materials, const Mixed& bc,
                                ImplicitOptions options={});
} // namespace heat2d
