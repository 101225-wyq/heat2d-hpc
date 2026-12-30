#pragma once
#include "heat2d/mixed.hpp"
#include "convection.hpp"
#include "wall_sweep.hpp"

namespace heat2d::detail {
struct Increment {
    Cooling cooling;
    double shift;
    double operator()(double r, double wall, double inner) const
    {
        if (shift!=0) return r*(2*(inner-wall+shift));
        return cooling(r,wall,inner);
    }

    // Only non-corner nodes on a free horizontal face. Dispatch once per
    // row and keep the same arithmetic order as operator() and Cooling.
    void middle(const double* wall, const double* inner, double* out, int nx,
                Diffusion rate) const
    {
        const auto sweep = [&](auto normal) {
            for (int i=1; i<nx; ++i) {
                const double xx=rate.rx*(wall[i-1]-2*wall[i]+wall[i+1]);
                out[i]=wall[i]+xx+normal(wall[i],inner[i]);
            }
        };
        const double ry=rate.ry, offset=shift;
        if (offset!=0) {
            sweep([=](double u, double v) { return ry*(2*(v-u+offset)); });
        } else if (cooling.bi==0) {
            sweep([=](double u, double v) { return (2*ry)*(v-u); });
        } else {
            // Apply the timestep factor before Bi to avoid overflowing
            // Bi*(ambient-u) under strong convection.
            const double weight=(2*ry)*cooling.bi, ambient=cooling.ambient;
            sweep([=](double u, double v) {
                return (2*ry)*(v-u)+weight*(ambient-u);
            });
        }
    }
};

struct MixedStep {
    Diffusion rate;
    Increment l, r, b, t;
    FixedSides fixed;
    double left, right, bottom, top;

    // data points at the first owned row, never the leading Halo.
    void project(double* data, int cols, int first, int owned, int rows) const;
    void row(const double* in, double* out, int cols, int j, int rows) const
    {
        wall_row(in,out,cols,j,rows,rate,l,r,b,t,fixed);
    }
    void row_wide(const double* in, double* out, int cols, int j, int rows) const
    {
        wall_row<false,true>(in,out,cols,j,rows,rate,l,r,b,t,fixed);
    }
    void row_tuned(const double* in, double* out, int cols, int j, int rows) const
    {
        wall_row<true,true>(in,out,cols,j,rows,rate,l,r,b,t,fixed);
    }
    void row_compact(const double* in, double* out, int cols, int j, int rows) const
    {
        wall_row<true>(in,out,cols,j,rows,rate,l,r,b,t,fixed);
    }
};

MixedStep mixed_step(int steps, double alpha, double k, double dt, double dx,
                     double dy, const Mixed& bc);
} // namespace heat2d::detail
