#pragma once
#include "check.hpp"
#include "heat2d/material.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>

namespace material_audit {
using Real=long double;

inline void record(Real& peak, Real value)
{
    CHECK(std::isfinite(value));
    peak=std::max(peak,std::abs(value));
}

// Reconstruct faces from physical coordinates, independently of the solver's
// axis widths, assembled row coefficients, physical wall logic and MPI halos.
inline Real width(const heat2d::Axis& axis, int i)
{
    const Real first=axis.node(i ? i-1 : i);
    const Real last=axis.node(i+1==axis.size() ? i : i+1);
    return (last-first)/2;
}

inline Real resistance(Real a, Real b, Real ka, Real kb)
{
    const Real mid=(a+b)/2;
    return std::abs(a-mid)/ka+std::abs(b-mid)/kb;
}

struct Balance {
    Real node=0, region=0, slab=0, step=0, cumulative=0;
    Real interface_heat=0, cut_heat=0, overlap_heat=0;
    Real input=0, output=0, thermostat=0;

    // Virtual row partitions in the OpenMP test, actual slabs for MPI.
    explicit Balance(int rows, int parts)
    {
        CHECK(parts>0 && rows>=parts);
        for (int part=0; part<parts; ++part)
            owner.insert(owner.end(),rows/parts+(part<rows%parts),part);
    }

    void observe(const heat2d::Field& result, const heat2d::RectilinearGrid& g,
                 const heat2d::MaterialMap& map, const heat2d::Mixed& bc, Real dt)
    {
        using namespace heat2d;
        const int cols=result.cols(), rows=result.rows();
        const auto* old=result.next(); // explicit Euler uses only the old temperatures for fluxes
        Real before=0, after=0, source=0, external=0;
        std::array<Real,2> change{}, across{};
        std::vector<Real> drift(owner.back()+1), cuts(drift.size());
        // These tests have exactly two material labels, distinguished by k.
        const auto group=[&](int p) { return int(map[p].conductivity!=map[0].conductivity); };
        for (int j=0; j<rows; ++j) {
            for (int i=0; i<cols; ++i) {
                const int p=j*cols+i, id=group(p), rank=owner[j];
                const Real dx=width(g.x,i), dy=width(g.y,j), area=dx*dy;
                const Real mass=area*map[p].capacity, power=area*map[p].source;
                const Real t=old[p], u=result.current()[p], k=map[p].conductivity;
                bool fixed=false;
                Real outward=0, wall=0;
                const auto face=[&](const Boundary& b, Real length) {
                    if (auto d=std::get_if<Dirichlet>(&b)) {
                        CHECK(t==d->temperature && t==u);
                        fixed=true;
                    } else if (auto n=std::get_if<NormalGradient>(&b)) {
                        wall-=length*k*n->g;
                    } else {
                        const auto r=std::get<Convection>(b);
                        wall+=length*r.h*(t-r.ambient);
                    }
                };
                const auto link=[&](int a, int b, Real length) {
                    const int q=b*cols+a;
                    const auto& axis=i==a ? g.y : g.x;
                    const auto loss=resistance(axis.node(i==a ? j : i),axis.node(i==a ? b : a),
                                               k,map[q].conductivity);
                    const Real flow=length*(t-old[q])/loss;
                    outward+=flow;
                    const bool boundary=id!=group(q), cut=rank!=owner[b];
                    // Accumulate the two outward orientations independently.
                    if (boundary) across[id]+=dt*flow;
                    if (cut) cuts[rank]+=dt*flow;
                    if (p<q) {
                        if (boundary) interface_heat+=dt*std::abs(flow);
                        if (cut) cut_heat+=dt*std::abs(flow);
                        if (boundary && cut) overlap_heat+=dt*std::abs(flow);
                    }
                };
                if (i) link(i-1,j,dy); else face(bc.left,dy);
                if (i+1<cols) link(i+1,j,dy); else face(bc.right,dy);
                if (j) link(i,j-1,dx); else face(bc.bottom,dx);
                if (j+1<rows) link(i,j+1,dx); else face(bc.top,dx);
                if (fixed) {
                    // A thermostat also balances the source and any natural corner face.
                    const Real reaction=power-outward-wall;
                    wall+=reaction;
                    thermostat+=dt*std::abs(reaction);
                }
                before+=mass*t;
                after+=mass*u;
                source+=dt*power;
                external+=dt*wall;
                const Real net=mass*(u-t)+dt*(wall-power);
                change[id]+=net;
                drift[rank]+=net;
                record(node,net+dt*outward);
            }
        }
        CHECK(std::abs(across[0]+across[1])<1e-15L);
        CHECK(std::abs(std::accumulate(cuts.begin(),cuts.end(),0.L))<1e-15L);
        for (std::size_t p=0; p<change.size(); ++p) record(region,change[p]+across[p]);
        for (std::size_t p=0; p<drift.size(); ++p) record(slab,drift[p]+cuts[p]);
        record(step,after-before+external-source);
        if (first) {
            initial=before;
            first=false;
        }
        input+=source;
        output+=external;
        record(cumulative,after-initial+output-input);
    }

private:
    std::vector<int> owner;
    Real initial=0;
    bool first=true;
};
} // namespace material_audit
