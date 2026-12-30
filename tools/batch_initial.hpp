#pragma once
#include "heat2d/experiment.hpp"
#include <vector>

namespace heat2d::batch {
// first is the global (1-based) index of the first owned row. Local
// rows 0 and rows()-1 are untouched, including internal MPI halos.
inline void generate(Field& field, int ny, int first, int id, bool parallel, bool factor)
{
    const int nx = field.cols()-2, rows = field.rows()-2;
    check_size(nx, ny);
    if (first<1 || first>ny-rows+1 || id<1 || id>6)
        throw std::invalid_argument("invalid local row range or case");
    const double pi = std::acos(-1.0);
    std::vector<double> xs, sx;
    if (factor) {
        xs.resize(nx+1);
        sx.resize(nx+1);
        for (int i=1; i<=nx; ++i) {
            xs[i] = static_cast<double>(i)/(nx+1);
            sx[i] = std::sin(pi*xs[i]);
        }
    }
    const auto row = [&](int j) {
        const double y = static_cast<double>(first+j-1)/(ny+1);
        if (factor) {
            const double sy = std::sin(pi*y);
            for (int i=1; i<=nx; ++i)
                field.set_inside(i,j,(1+xs[i]+0.5*y)*sx[i]*sy);
        } else {
            for (int i=1; i<=nx; ++i) {
                const double x = static_cast<double>(i)/(nx+1);
                field.set_inside(i,j,(1+x+0.5*y)*std::sin(pi*x)*std::sin(pi*y));
            }
        }
    };
    if (parallel) {
        #pragma omp parallel for num_threads(2) schedule(static) default(none) shared(row) firstprivate(rows)
        for (int j=1; j<=rows; ++j) row(j);
    } else {
        for (int j=1; j<=rows; ++j) row(j);
    }
    const int local = 1+(7-id)*ny/7-first+1;
    if (local>=1 && local<=rows)
        field.set_inside(1+id*nx/7,local,2.0+id);
}
} // namespace heat2d::batch
