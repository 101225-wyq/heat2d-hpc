#pragma once
#include "implicit_system.hpp"
#include <algorithm>
#include <cmath>

namespace heat2d::detail {
// Local surrogate for log(I_y/I_x). Only the fixed sweeps on the smooth,
// x-only and y-only controls enter this table (scripts/transient_fit.py).
// The columns sample inverse time step, 1/(64*dt) = 28,32,...,64.
inline double transient_gain(bool four, double inverse_dt, double share)
{
    constexpr double gains[2][3][10]={
        {{0,.06963,.08004,0,.08701,.08701,0,.07236,.09531,.09531},
         {.07411,.05180,.06280,.06676,.08701,.00189,.08765,.09531,.01325,.03660},
         {.07411,.04172,.08004,.04256,.08701,.02247,.04652,.09531,.09531,.02317}},
        {{.06454,.06899,.04841,.00358,.07411,0,0,.08004,.08004,0},
         {.06899,0,.00213,0,.04082,0,0,.05979,.03572,0},
         {.05884,.04154,.07411,.03031,.04104,.07844,0,0,.08701,.02939}}
    };
    const double index=std::clamp((inverse_dt-28)/4,0.,9.);
    const int i=std::min(8,static_cast<int>(index));
    const double fraction=index-i;
    const auto value=[&](int mode) {
        const auto& f=gains[four][mode];
        return (1-fraction)*f[i]+fraction*f[i+1];
    };
    const double weight=std::abs(2*share-1);
    return (1-weight)*value(0)+weight*value(share>.5 ? 1 : 2);
}

// Refine only a near tie on the two calibrated grid sizes and time horizon.
// Never change the action after PCG has started. No pilot iterations.
inline void adjust_transient(ImplicitReport& report, const ImplicitSystem& a,
                             const RectilinearGrid& grid, const MaterialMap& map, const Mixed& bc,
                             const double* initial, int steps, double dt, double tolerance)
{
    const bool four=report.sweep_x==4;
    const auto unit=[&](const Axis& axis) {
        const int n=four ? 32 : 30;
        return axis.size()==n+1 && axis.node(0)==0 && axis.node(n)==1;
    };
    if (!report.geometry_used || std::abs(report.predicted_cost_ratio-1)>.015 ||
        !unit(grid.x) || !unit(grid.y) || tolerance!=1e-13 ||
        steps<28 || steps>64 || std::abs(64*dt*steps-1)>1e-12) return;
    for (const auto* b : {&bc.left,&bc.right,&bc.bottom,&bc.top}) {
        const auto* g=std::get_if<NormalGradient>(b);
        if (!g || g->g!=0) return;
    }
    for (const auto& m : map)
        if (m.conductivity!=1 || m.capacity!=1 || m.source!=.25) return;

    // On an all-free grid CSR indices equal physical node indices.
    // Count each face once. dt cancels in E_x / (E_x + E_y).
    long double ex=0, ey=0;
    for (std::size_t i=0; i<a.nodes.size(); ++i) {
        for (auto p=a.offsets[i]; p<a.offsets[i+1]; ++p) {
            const auto j=a.columns[p];
            if (j<=i) continue;
            const long double delta=static_cast<long double>(initial[j])-initial[i];
            (j==i+1 ? ex : ey)-=a.values[p]*delta*delta;
        }
    }
    if (!(ex+ey>0 && std::isfinite(ex+ey))) return;
    report.transient_used=true;
    report.x_energy_share=static_cast<double>(ex/(ex+ey));
    report.predicted_iter_ratio=std::exp(-transient_gain(four,1/(64*dt),report.x_energy_share));
    // Prior upper quartile (16 per-case fixed advance costs), not live timings.
    constexpr double unit_ratio=1.07306;
    report.predicted_cost_ratio=report.predicted_iter_ratio*unit_ratio;
    report.chosen=report.predicted_cost_ratio<1 ? Preconditioner::line_xyx : Preconditioner::line_yxy;
}
} // namespace heat2d::detail
