#pragma once
#include "heat2d/mixed.hpp"
#include "check.hpp"

namespace mixed_test {
using namespace heat2d;
constexpr int nx=6, ny=4, steps=200;
constexpr double alpha=0.5, k=2, dx=0.25, dy=0.125;

struct HeatCase { const char* name; Mixed bc; };
inline const HeatCase transient[] = {
    {"left_fixed",{Dirichlet{40},Convection{2,0},NormalGradient{4},Convection{2,10}}},
    {"bottom_fixed",{NormalGradient{-2},Convection{8,60},Dirichlet{10},NormalGradient{3}}},
    {"two_fixed",{Dirichlet{30},NormalGradient{-1},Dirichlet{30},Convection{25,5}}}
};

inline double width(int i, int n, double spacing)
{
    return i==0 || i==n ? spacing/2 : spacing;
}

struct Plate {
    double hx=dx, hy=dy, conductivity=k, diffusivity=alpha;
};

inline long double energy(const Field& f, Plate plate = {})
{
    const int nx=f.cols()-1, ny=f.rows()-1;
    long double integral=0;
    for (int j=0; j<=ny; ++j)
        for (int i=0; i<=nx; ++i)
            integral += width(i,nx,plate.hx)*width(j,ny,plate.hy)*f.at(i,j);
    return (plate.conductivity/plate.diffusivity)*integral;
}

struct Heat {
    long double prescribed=0, gradient=0, convection=0, corner=0;
    long double total() const { return prescribed+gradient+convection; }
};

// Independently predict outward power from OLD nodal temperatures only.
// The reservoir at a fixed node balances the internal link and the
// adjacent natural half face. Do not infer this reaction from energy drift.
inline Heat power(const Field& f, const Mixed& bc, Plate plate = {})
{
    const int nx=f.cols()-1, ny=f.rows()-1;
    Heat q;
    const auto face=[&](const Boundary& side, double wall, double inner,
                        double spacing, double area, bool fixed_end) {
        if (auto d=std::get_if<Dirichlet>(&side)) {
            CHECK(wall==d->temperature);
            q.prescribed += area*plate.conductivity*(inner-wall)/spacing;
            return;
        }
        double flux;
        if (auto n=std::get_if<NormalGradient>(&side)) {
            flux=-plate.conductivity*n->g;
            q.gradient += area*flux;
        } else {
            const auto r=std::get<Convection>(side);
            flux=r.h*(wall-r.ambient);
            q.convection += area*flux;
        }
        if (fixed_end) {
            q.prescribed -= area*flux;
            q.corner += area*flux;
        }
    };
    const auto fixed=[](const Boundary& side) { return std::holds_alternative<Dirichlet>(side); };
    for (int j=0; j<=ny; ++j) {
        const bool end=(j==0 && fixed(bc.bottom)) || (j==ny && fixed(bc.top));
        face(bc.left,f.at(0,j),f.at(1,j),plate.hx,width(j,ny,plate.hy),end);
        face(bc.right,f.at(nx,j),f.at(nx-1,j),plate.hx,width(j,ny,plate.hy),end);
    }
    for (int i=0; i<=nx; ++i) {
        const bool end=(i==0 && fixed(bc.left)) || (i==nx && fixed(bc.right));
        face(bc.bottom,f.at(i,0),f.at(i,1),plate.hy,width(i,nx,plate.hx),end);
        face(bc.top,f.at(i,ny),f.at(i,ny-1),plate.hy,width(i,nx,plate.hx),end);
    }
    return q;
}
} // namespace mixed_test
