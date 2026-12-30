#pragma once
#include "heat2d/solver.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace heat2d::detail {
// Smooth unit-square eigenmodes with nonzero corner error. Require
// second-order joint refinement in both norms and at the corners.
template<class Mode, class Advance>
void verify_wall_mode(Mode mode, Advance advance, std::ostream& out=std::cout)
{
    constexpr double end = 1.0/16;
    double prev_max = 0, prev_l2 = 0, prev_corner = 0;
    out << "N,steps,dt,time,max_error,l2_error,edge_max,corner_max,order_max,order_l2\n";
    for (int n : {16,32,64,128}) {
        const double dx = 1.0/n, dt = dx*dx/8;
        const int steps = n*n/2;
        Field f = mode(n,0), exact = mode(n,end);
        advance(f,steps,dt,dx);
        const double maximum = max_difference(f,exact);
        double sum = 0, edge = 0, corner = 0;
        for (int j=0; j<=n; ++j)
            for (int i=0; i<=n; ++i) {
                const bool x = i==0 || i==n, y = j==0 || j==n;
                const double err = std::abs(f.at(i,j)-exact.at(i,j));
                if (x || y) edge = std::max(edge,err);
                if (x && y) corner = std::max(corner,err);
                sum += (x ? 0.5 : 1)*(y ? 0.5 : 1)*err*err;
            }
        const double l2 = std::sqrt(sum)*dx;
        if (!(maximum>0 && l2>0 && corner>0 && steps*dt==end))
            throw std::runtime_error("invalid grid verification");
        out << n << ',' << steps << ',' << dt << ',' << end << ',' << maximum
                  << ',' << l2 << ',' << edge << ',' << corner << ',';
        if (prev_max>0) {
            const double p = std::log2(prev_max/maximum), q = std::log2(prev_l2/l2);
            const double c = std::log2(prev_corner/corner);
            if (!(p>1.9 && p<2.1 && q>1.9 && q<2.1 && c>1.9 && c<2.1))
                throw std::runtime_error("wall convergence outside (1.9,2.1)");
            out << p << ',' << q;
        } else out << ',';
        out << '\n';
        prev_max = maximum;
        prev_l2 = l2;
        prev_corner = corner;
    }
}
} // namespace heat2d::detail
