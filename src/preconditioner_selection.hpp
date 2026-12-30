#pragma once
#include "implicit_system.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tuple>

namespace heat2d::detail {
// Sum only free/free faces across each cut. The common time step multiplies
// all conductances equally. Retain spatial order for both runs and tiling.
struct CutWeights {
    std::vector<long double> x, y;

    CutWeights(const ImplicitSystem& a, std::size_t cols)
    {
        const auto n=a.nodes.size();
        if (!n || !cols) throw std::logic_error("empty free grid");
        std::size_t width=1;
        while (width<n && a.nodes[width]/cols==a.nodes.front()/cols) ++width;
        if (n%width) throw std::logic_error("nonrectangular free grid");
        x.resize(width-1);
        y.resize(n/width-1);
        for (std::size_t p=0; p<n; ++p) {
            for (auto k=a.offsets[p]; k<a.offsets[p+1]; ++k) {
                const auto q=a.columns[k];
                if (q<=p) continue;
                const double w=-a.values[k];
                if (!(w>0 && std::isfinite(w)) || q>=n)
                    throw std::logic_error("invalid free edge weight");
                if (q==p+1 && p%width+1<width) x[p%width]+=w;
                else if (q==p+width) y[p/width]+=w;
                else throw std::logic_error("expected five-point stencil");
            }
        }
    }
};

struct Strength {
    std::size_t count=0, longest=0, sweep=0;
    long double bottleneck=0, peak=1;
    std::size_t start=0;  // first cut of the first longest high run
};

// Keep the spatial order of the weights intact by partitioning a copy.
inline Strength strength(const std::vector<long double>& weights, bool legacy)
{
    if (weights.empty()) return {};
    auto copy=weights;
    const auto middle=copy.begin()+(copy.size()-1)/2;
    std::nth_element(copy.begin(),middle,copy.end());
    const long double base=*middle;
    const long double sweep_threshold=8*base;
    const long double threshold=legacy ? sweep_threshold : 2*base;
    Strength s;
    s.peak=base;
    std::size_t run=0, high=0;
    for (std::size_t i=0; i<weights.size(); ++i) {
        const auto w=weights[i];
        s.peak=std::max(s.peak,w);
        if (w>=threshold) {
            ++s.count;
            s.longest=std::max(s.longest,++run);
        } else run=0;
        if (legacy) continue;
        if (w>=sweep_threshold) {
            if (++high>s.sweep) {
                s.sweep=high;
                s.start=i+1-high;
            }
            // A triple crosses every possible 3-node tiling. Isolated
            // peaks are kept separate from the strength of that chain.
            if (high>=3)
                s.bottleneck=std::max(s.bottleneck,std::min({w,weights[i-1],weights[i-2]}));
        } else high=0;
    }
    if (legacy) s.sweep=s.longest;
    s.peak/=base;
    if (s.bottleneck>0) s.bottleneck/=base;
    return s;
}

// A single short-gap run can be described by its wall distance, length
// and compression. Reject other shapes instead of extrapolating the fit.
inline bool quarter_chain(const Strength& s, const std::vector<long double>& cuts)
{
    const auto n=cuts.size(), k=s.sweep;
    const auto wall=std::min(s.start,n-s.start-k);
    if (s.count!=k || 16*wall<3*n || 16*wall>5*n) return false;
    // Two constant conductance levels, to coordinate roundoff.
    for (std::size_t i=0; i<n; ++i) {
        const auto level=cuts[(i>=s.start && i<s.start+k) ? s.start : 0];
        if (std::abs(cuts[i]-level)>1e-10L*level) return false;
    }
    return true;
}

// Lower medians of log(I_weak/I_strong), from four neighbouring placements
// per knot. Columns (strong, weak) = (16,8), (24,16), (32,16).
// Rows correspond to 28, 32 and 36 intervals. See geometry_fit.py.
inline bool geometry_gain(const CutWeights& cuts, const Strength& x, const Strength& y,
                          double& gain)
{
    const auto n=cuts.x.size(), k=x.sweep;
    if (n<28 || n>36 || n!=cuts.y.size() || (k!=3 && k!=4) || k!=y.sweep ||
        !quarter_chain(x,cuts.x) || !quarter_chain(y,cuts.y)) return false;
    constexpr double fit[2][3][3]={
        {{.0800,0,.0424},{.0457,.0623,.0535},{.0124,0,0}},
        {{.1097,.0551,.0410},{.0941,.0669,.0579},{.0645,0,.0270}}
    };
    // Invert q=(n*r-k)/(n-k). Barycentric weights in compression space.
    const auto rx=(x.bottleneck*(n-k)+k)/n, ry=(y.bottleneck*(n-k)+k)/n;
    const auto weak=std::min(rx,ry), strong=std::max(rx,ry);
    const double a=(16-weak)/8, c=(strong-weak-8)/8, b=1-a-c;
    if (std::min({a,b,c}) < -1e-10) return false;
    const auto interpolate=[&](int row) {
        const auto& f=fit[k-3][row];
        return std::max(0.,a*f[0]+b*f[1]+c*f[2]);
    };
    const int lo=n<=32 ? 0 : 1;
    const double t=(n-28-4*lo)/4.;
    gain=(rx>ry ? 1. : -1.)*((1-t)*interpolate(lo)+t*interpolate(lo+1));
    return true;
}

// Frozen local fit, see scripts/cost_calibrate.py. Estimate log(Iy/Ix)
// from the contrast of long chains, or from a chain vs the other peak.
// The two orders factor the same lines. Compare advance costs only.
inline Preconditioner sweep_order(const Strength& x, const Strength& y, ImplicitReport& report,
                                  const CutWeights* geometry)
{
    constexpr double x_ns=289, y_ns=273;  // per unknown and PCG iteration
    double gain=0;
    report.geometry_used=geometry && geometry_gain(*geometry,x,y,gain);
    if (!report.geometry_used) {
        const bool both=x.sweep>=3 && y.sweep>=3;
        const auto qx=x.sweep>=3 ? x.bottleneck : x.peak;
        const auto qy=y.sweep>=3 ? y.bottleneck : y.peak;
        const auto limit=both ? 3.L : 4.L;
        const auto contrast=static_cast<double>(std::clamp(std::log2(qx/qy),-limit,limit));
        gain=both ? .037*contrast : (x.sweep>=3 ? .069 : -.069)+.068*contrast;
    }
    report.predicted_iter_ratio=std::exp(-gain);
    report.predicted_cost_ratio=report.predicted_iter_ratio*x_ns/y_ns;
    return report.predicted_cost_ratio<1 ? Preconditioner::line_xyx : Preconditioner::line_yxy;
}

// Resolve once per system. No trial solves or changes inside PCG.
inline void select_preconditioner(const CutWeights& cuts, ImplicitReport& report,
                                  Preconditioner policy)
{
    const bool legacy=policy==Preconditioner::adaptive_v1;
    const auto x=strength(cuts.x,legacy), y=strength(cuts.y,legacy);
    report.strong_x=x.count;
    report.strong_y=y.count;
    report.run_x=x.longest;
    report.run_y=y.longest;
    report.sweep_x=x.sweep;
    report.sweep_y=y.sweep;
    if (std::max(x.sweep,y.sweep)>=3) {
        if (policy==Preconditioner::sweep_cost || policy==Preconditioner::sweep_geometry) {
            report.chosen=sweep_order(x,y,report,policy==Preconditioner::sweep_geometry ? &cuts : nullptr);
            return;
        }
        // For equal spans, require a clear advantage to outweigh the observed
        // higher per-iteration cost of XYX on this row-major implementation.
        const bool horizontal=legacy ? std::tie(x.longest,x.count)>std::tie(y.longest,y.count)
                                     : x.sweep>y.sweep ||
                                       (x.sweep==y.sweep && x.bottleneck>1.125L*y.bottleneck);
        report.chosen=horizontal ? Preconditioner::line_xyx : Preconditioner::line_yxy;
    } else {
        // Two consecutive cuts fit a triplet. Longer moderate chains do
        // not, so keep the less expensive pair factorization in that case.
        report.chosen=std::max(x.longest,y.longest)==2
                      ? Preconditioner::block_var : Preconditioner::block_auto;
    }
}
} // namespace heat2d::detail
