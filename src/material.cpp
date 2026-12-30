#include "material_step.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace heat2d {
// Two equal half gaps in series. Avoid multiplying the conductivities.
long double detail::harmonic(double a, double b)
{
    const long double lo=std::min(a,b), hi=std::max(a,b);
    return lo*(2/(1+lo/hi));
}

void detail::validate_materials(const RectilinearGrid& grid, const MaterialMap& map)
{
    const int cols=grid.x.size(), rows=grid.y.size();
    if (cols<3 || rows<3 || map.size()!=static_cast<std::size_t>(cols)*rows)
        throw std::invalid_argument("expected one material per grid node");
    detail::validate_nodes(map.data(),map.size());
}

void detail::validate_nodes(const Material* nodes, std::size_t count)
{
    for (std::size_t i=0; i<count; ++i) {
        const auto& m=nodes[i];
        if (!(m.conductivity>0 && m.capacity>0 && std::isfinite(m.conductivity)
              && std::isfinite(m.capacity) && std::isfinite(m.source)))
            throw std::invalid_argument("expected finite k > 0, capacity > 0 and finite source");
    }
}

namespace {
using detail::harmonic;
using detail::AxisWeight;
using detail::checked_coefficient;

AxisWeight axis_weights(const Axis& axis, int i, const Material* m, int stride,
                        const Boundary& low, const Boundary& high, long double source)
{
    AxisWeight r;
    const long double scale=1/(static_cast<long double>(m->capacity)*axis.width(i));
    if (i==0 || i==axis.size()-1) {
        const auto& side=i==0 ? low : high;
        if (const auto* d=std::get_if<Dirichlet>(&side)) {
            r.fixed=checked_coefficient(d->temperature);
            return r;
        }
        if (const auto* n=std::get_if<NormalGradient>(&side)) {
            source+=scale*m->conductivity*n->g;
        } else {
            const auto c=std::get<Convection>(side);
            if (!(c.h>=0)) throw std::invalid_argument("expected nonnegative h");
            r.cooling=checked_coefficient(scale*c.h);
            r.ambient=checked_coefficient(c.ambient);
        }
    }
    if (i>0)
        r.minus=checked_coefficient(scale*harmonic(m->conductivity,m[-stride].conductivity)/axis.spacing(i-1));
    if (i+1<axis.size())
        r.plus=checked_coefficient(scale*harmonic(m->conductivity,m[stride].conductivity)/axis.spacing(i));
    r.source=checked_coefficient(source);
    return r;
}

// Interior faces are present and nonzero after coefficient validation.
// Keep the scalar operation order, including the source on the x axis.
// Separate the rare wide fallback from the vectorizable sweep.
void compact_interior(const double* old, double* out, const double* weights,
                      int n, bool& ok) noexcept
{
    const int stride=n+2;
    const double* xm=weights;
    const double* xp=xm+n;
    const double* ym=xp+n;
    const double* yp=ym+n;
    const double* source=yp+n;
    const double* lower=old-stride;
    const double* upper=old+stride;
    unsigned bad=0;
    for (int i=0; i<n; ++i) {
        const double t=old[i];
        const double dx=(source[i]+xm[i]*(old[i-1]-t))+xp[i]*(old[i+1]-t);
        const double dy=(0.0+ym[i]*(lower[i]-t))+yp[i]*(upper[i]-t);
        const double value=t+(dx+dy);
        out[i]=value;
        bad|=!std::isfinite(value);
    }
    if (!bad) return;
    for (int i=0; i<n; ++i) {
        if (std::isfinite(out[i])) continue;
        AxisWeight x, y;
        x.minus=xm[i];
        x.plus=xp[i];
        x.source=source[i];
        y.minus=ym[i];
        y.plus=yp[i];
        out[i]=detail::nonuniform_update(old+i,stride,x,y,ok);
    }
}

// Signed stride addresses only the inward temperature row. In a free wall
// node, y contributes either a flux source or a cooling term, never both.
template<bool cooling>
void compact_wall(const double* old, double* out, const double* weights,
                  int inward, double ambient, bool& ok) noexcept
{
    const int n=std::abs(inward)-2;
    const double* xm=weights;
    const double* xp=xm+n;
    const double* normal=xp+n;
    const double* source=normal+n;
    const double* wall=source+n;
    const double* neighbour=old+inward;
    unsigned bad=0;
    for (int i=0; i<n; ++i) {
        const double t=old[i];
        const double dx=(source[i]+xm[i]*(old[i-1]-t))+xp[i]*(old[i+1]-t);
        double dy=(cooling ? 0.0 : wall[i])+normal[i]*(neighbour[i]-t);
        if constexpr (cooling) dy+=wall[i]*(ambient-t);
        const double value=t+(dx+dy);
        out[i]=value;
        bad|=!std::isfinite(value);
    }
    if (!bad) return;
    for (int i=0; i<n; ++i) {
        if (std::isfinite(out[i])) continue;
        AxisWeight x, y;
        x.minus=xm[i];
        x.plus=xp[i];
        x.source=source[i];
        if (inward>0) y.plus=normal[i];
        else y.minus=normal[i];
        if constexpr (cooling) {
            y.cooling=wall[i];
            y.ambient=ambient;
        } else y.source=wall[i];
        out[i]=detail::nonuniform_update(old+i,n+2,x,y,ok);
    }
}

} // namespace

double detail::MaterialRow::prepare(const RectilinearGrid& grid, const Mixed& bc, int j,
                                    const Material* row, double dt, bool compact, bool wall)
{
    const int cols=grid.x.size();
    // Use the global row number: an MPI cut has neighbours on both sides.
    const bool end=j==0 || j==grid.y.size()-1;
    const bool pack=compact && (!end || wall);
    const auto n=static_cast<std::size_t>(cols-2);
    if (dt!=0) {
        inward=pack && end ? (j==0 ? cols : -cols) : 0;
        const bool fixed=inward && std::holds_alternative<Dirichlet>(j==0 ? bc.bottom : bc.top);
        cells.resize(pack ? 2 : cols);
        packed.resize(pack && !fixed ? 5*n : 0);
    }
    double limit=std::numeric_limits<double>::max();
    for (int i=0; i<cols; ++i) {
        const auto* m=row+i;
        // Add q/C once, independently of the number of exposed faces.
        const long double source=static_cast<long double>(m->source)/m->capacity;
        Node cell{axis_weights(grid.x,i,m,1,bc.left,bc.right,source),
                  axis_weights(grid.y,j,m,cols,bc.bottom,bc.top,0)};
        if (cell.x.fixed && cell.y.fixed && cell.x.fixed!=cell.y.fixed)
            throw std::invalid_argument("conflicting Dirichlet values at a corner");
        if (!cell.fixed()) {
            // Apply both the analytical bound and the loss of the rounded weights.
            const long double bound=1/(cell.x.loss(1)+cell.y.loss(1));
            if (bound<limit) {
                limit=checked_coefficient(bound);
                if (limit>bound) limit=std::nextafter(limit,0.);
            }
            while (limit>0 && cell.x.loss(limit)+cell.y.loss(limit)>1)
                limit=std::nextafter(limit,0.);
            if (limit<=0) throw std::invalid_argument("unrepresentable material stability limit");
            if (dt!=0) {
                if (dt>limit) throw std::invalid_argument("dt exceeds material stability limit");
                cell.x.scale(dt);
                cell.y.scale(dt);
            }
        }
        if (dt==0) continue;
        if (!pack) cells[i]=cell;
        else if (i==0 || i==cols-1) cells[i==0 ? 0 : 1]=cell;
        else if (!packed.empty()) {
            const auto p=static_cast<std::size_t>(i-1);
            packed[p]=cell.x.minus;
            packed[n+p]=cell.x.plus;
            if (inward) {
                packed[2*n+p]=inward>0 ? cell.y.plus : cell.y.minus;
                packed[3*n+p]=cell.x.source;
                packed[4*n+p]=cell.y.cooling ? cell.y.cooling : cell.y.source;
            } else {
                packed[2*n+p]=cell.y.minus;
                packed[3*n+p]=cell.y.plus;
                packed[4*n+p]=cell.x.source;
            }
        }
    }
    return limit;
}

void detail::MaterialRow::project(double* values) const noexcept
{
    if (inward || !packed.empty()) {
        const int n=inward ? std::abs(inward)-2 : static_cast<int>(packed.size()/5);
        if (const auto value=cells.front().fixed()) values[0]=*value;
        if (const auto value=cells.back().fixed()) values[n+1]=*value;
        if (inward && cells.front().y.fixed) std::fill_n(values+1,n,*cells.front().y.fixed);
        return;
    }
    for (std::size_t i=0; i<cells.size(); ++i)
        if (const auto value=cells[i].fixed()) values[i]=*value;
}

bool detail::MaterialRow::update(const double* old, double* out) const noexcept
{
    bool ok=true;
    if (inward || !packed.empty()) {
        const int n=inward ? std::abs(inward)-2 : static_cast<int>(packed.size()/5);
        const auto edge=[&](int i, const Node& cell) {
            if (const auto value=cell.fixed()) out[i]=*value;
            else out[i]=nonuniform_update(old+i,n+2,cell.x,cell.y,ok);
        };
        edge(0,cells.front());
        const auto& y=cells.front().y;
        if (!inward) compact_interior(old+1,out+1,packed.data(),n,ok);
        else if (y.fixed) std::fill_n(out+1,n,*y.fixed);
        // The whole face shares the boundary kind and ambient temperature.
        // Zero h follows the flux path, avoiding 0*(ambient-t) on extreme inputs.
        else if (y.cooling) compact_wall<true>(old+1,out+1,packed.data(),inward,y.ambient,ok);
        else compact_wall<false>(old+1,out+1,packed.data(),inward,0,ok);
        edge(n+1,cells.back());
        return ok;
    }
    for (std::size_t i=0; i<cells.size(); ++i) {
        const auto& cell=cells[i];
        if (const auto value=cell.fixed()) out[i]=*value;
        else out[i]=nonuniform_update(old+i,static_cast<int>(cells.size()),cell.x,cell.y,ok);
    }
    return ok;
}

double material_dt_limit(const RectilinearGrid& grid, const MaterialMap& map, const Mixed& bc)
{
    detail::validate_materials(grid,map);
    double limit=std::numeric_limits<double>::max();
    detail::MaterialRow query;
    for (int j=0; j<grid.y.size(); ++j) {
        const auto* row=map.data()+static_cast<std::size_t>(j)*grid.x.size();
        limit=std::min(limit,query.prepare(grid,bc,j,row,0));
    }
    return limit;
}

void advance_material(Field& field, int steps, double dt, const RectilinearGrid& grid,
                      const MaterialMap& map, const Mixed& bc, const AdvanceProbe* probe)
{
    if (field.cols()!=grid.x.size() || field.rows()!=grid.y.size())
        throw std::invalid_argument("field and grid dimensions differ");
    detail::validate_materials(grid,map);
    if (steps<0 || !(dt>0 && std::isfinite(dt)))
        throw std::invalid_argument("invalid material step count or dt");
    const auto cols=static_cast<std::size_t>(field.cols());
    std::vector<detail::MaterialRow> rows(field.rows());
    for (std::size_t j=0; j<rows.size(); ++j)
        rows[j].prepare(grid,bc,j,map.data()+j*cols,dt);
    for (std::size_t j=0; j<rows.size(); ++j)
        rows[j].project(field.exchange_data()+j*cols);
    if (probe && probe->ready) probe->ready(probe->context);
    for (int t=0; t<steps; ++t) {
        for (std::size_t j=0; j<rows.size(); ++j)
            if (!rows[j].update(field.current()+j*cols,field.next()+j*cols))
                throw std::overflow_error("non-finite or out-of-range temperature");
        field.swap_buffers();
        if (probe && probe->step) probe->step(probe->context,field,t+1);
    }
}
} // namespace heat2d
