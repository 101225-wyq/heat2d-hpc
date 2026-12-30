#pragma once
#include "heat2d/solver.hpp"
#include <algorithm>
#include <cstddef>

namespace heat2d::detail {
struct FixedSides {
    bool left=false, right=false, bottom=false, top=false;
};

// The optional mixed hybrid wide paths promise distinct
// source and destination buffers. No alignment promise: stride can be odd.
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)
__attribute__((target("avx2,prefer-vector-width=256"),optimize("fp-contract=off")))
inline void independent_interior(const double* __restrict__ row, double* __restrict__ out,
                                 int stride, Diffusion rate)
{
    for (int i=1; i<stride-1; ++i)
        out[i]=stencil(row+i,stride,rate);
}
#else
inline void independent_interior(const double* row, double* out, int stride, Diffusion rate)
{
    update_row(row,out,stride,rate);
}
#endif

// j is the GLOBAL row index. A rank-local endpoint can be an ordinary
// interior row, with two physical side-wall nodes and two Halo neighbors.
template<bool compact=false, bool wide=false, class Face>
inline void wall_row(const double* row, double* out, int stride, int j, int rows,
                     Diffusion rate, const Face& left, const Face& right,
                     const Face& bottom, const Face& top, FixedSides fixed)
{
    const int nx = stride-1, ny = rows-1;
    // Eliminate each ghost independently, including both at corners.
    // Outward derivative g gives ghost = inner + 2*h*g on either side.
    const auto edge = [&](int i) {
        // The current layer was projected before the first step.
        // Skip both flux terms at a constrained corner.
        if ((i==0 && fixed.left) || (i==nx && fixed.right) ||
            (j==0 && fixed.bottom) || (j==ny && fixed.top)) {
            out[i] = row[i];
            return;
        }
        const double* u = row+i;
        const double xx = i==0  ? left(rate.rx,*u,u[1]) :
                          i==nx ? right(rate.rx,*u,u[-1]) :
                                  rate.rx*(u[-1]-2*(*u)+u[1]);
        const double yy = j==0  ? bottom(rate.ry,*u,u[stride]) :
                          j==ny ? top(rate.ry,*u,u[-stride]) :
                                  rate.ry*(u[-stride]-2*(*u)+u[stride]);
        out[i] = *u + xx + yy;
    };
    if (j==0 || j==ny) {
        if constexpr (compact) {
            if (j==0 ? fixed.bottom : fixed.top) {
                std::copy_n(row,stride,out);
            } else {
                edge(0);
                const auto& face=j==0 ? bottom : top;
                face.middle(row,j==0 ? row+stride : row-stride,out,nx,rate);
                edge(nx);
            }
        } else {
            for (int i=0; i<=nx; ++i) edge(i);
        }
    } else {
        edge(0);
        if constexpr (wide) independent_interior(row,out,stride,rate);
        else update_row(row,out,stride,rate);
        edge(nx);
    }
}

// Each face returns its full axis contribution, using the old wall and
// inward neighbor. Pass the diffusion number before applying strong cooling.
template<class Face>
void wall_sweep(Field& field, int steps, Diffusion rate, Face left, Face right,
                Face bottom, Face top, FixedSides fixed = {})
{
    const int ny = field.rows()-1, stride = field.cols();
    for (int step=0; step<steps; ++step) {
        const double* old = field.current();
        double* next = field.next();
        for (int j=0; j<=ny; ++j) {
            const auto offset = static_cast<std::size_t>(j)*stride;
            wall_row(old+offset,next+offset,stride,j,field.rows(),rate,
                     left,right,bottom,top,fixed);
        }
        field.swap_buffers();
    }
}
} // namespace heat2d::detail
