#include "nonuniform_step.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace heat2d {
Axis::Axis(std::vector<double> nodes) : nodes_(std::move(nodes))
{
    if (nodes_.size()<3 || nodes_.size()>std::numeric_limits<int>::max())
        throw std::invalid_argument("need at least three nodes per axis within int range");
    for (int i=0; i<size()-1; ++i) {
        const double gap=spacing(i);
        if (!(gap>0 && std::isfinite(gap) && gap/2>0))
            throw std::invalid_argument("expected increasing finite coordinates with usable gaps");
    }
}

Axis Axis::stretched(int intervals, double length, double bias)
{
    if (intervals<2 || intervals==std::numeric_limits<int>::max() ||
        !(length>0 && std::isfinite(length) && std::abs(bias)<1))
        throw std::invalid_argument("expected intervals >= 2, positive finite length and |bias| < 1");
    std::vector<double> nodes(intervals+1);
    for (int i=0; i<=intervals; ++i) {
        const double s=static_cast<double>(i)/intervals;
        nodes[i]=length*(s*(1+bias*(s-1)));
    }
    return Axis(std::move(nodes));
}

double Axis::spacing(int i) const
{
    if (i<0 || i>=size()-1) throw std::out_of_range("invalid interval index");
    return nodes_[i+1]-nodes_[i];
}

double Axis::width(int i) const
{
    if (i<0 || i>=size()) throw std::out_of_range("invalid node index");
    return (i==0 ? 0 : spacing(i-1)/2) + (i==size()-1 ? 0 : spacing(i)/2);
}

double detail::checked_coefficient(long double v)
{
    if (!(std::abs(v)<=std::numeric_limits<double>::max()) || (v!=0 && static_cast<double>(v)==0))
        throw std::invalid_argument("unrepresentable nonuniform coefficient");
    return static_cast<double>(v);
}

void detail::AxisWeight::scale(double dt)
{
    for (double* value : {&minus,&plus,&cooling,&source}) {
        const double weight=dt*(*value);
        if (!std::isfinite(weight) || (*value!=0 && weight==0))
            throw std::invalid_argument("unrepresentable time-step weight");
        *value=weight;
    }
}

namespace {
using Row=detail::AxisWeight;
using detail::checked_coefficient;

template<class Real>
Real change(const Row& r, const double* p, int stride)
{
    const Real center=*p;
    Real delta=r.source;
    if (r.minus) delta+=r.minus*(p[-stride]-center);
    if (r.plus) delta+=r.plus*(p[stride]-center);
    if (r.cooling) delta+=r.cooling*(r.ambient-center);
    return delta;
}

} // namespace

// A finite, representable update can have an overflowing intermediate
// difference when the neighbours have large opposite temperatures.
double detail::nonuniform_update(const double* p, int stride, const Row& x, const Row& y,
                                bool& valid) noexcept
{
    const double result=*p+(change<double>(x,p,1)+change<double>(y,p,stride));
    if (std::isfinite(result)) return result;
    const long double wide=*p+(change<long double>(x,p,1)+change<long double>(y,p,stride));
    if (!(std::abs(wide)<=std::numeric_limits<double>::max())) {
        valid=false;
        return *p;
    }
    return static_cast<double>(wide);
}

namespace {
#ifdef HEAT2D_NONUNIFORM_PACKED
// Interior coefficients have no source or cooling term. Both y neighbours
// exist, including halo rows on interior MPI cuts. Keep the scalar grouping.
bool interior(const double* old, double* out, int stride, const double* minus,
              const double* plus, double low, double high) noexcept
{
    const double* lower=old-stride;
    const double* upper=old+stride;
    unsigned bad=0;
    for (int i=1; i<stride-1; ++i) {
        const double t=old[i];
        const double dx=(0.0+minus[i]*(old[i-1]-t))+plus[i]*(old[i+1]-t);
        const double dy=(0.0+low*(lower[i]-t))+high*(upper[i]-t);
        const double value=t+(dx+dy);
        out[i]=value;
        bad|=!std::isfinite(value);
    }
    return bad==0;
}
#endif

struct Line {
    std::vector<Row> rows;
    long double maximum=0;

    Line(const Axis& a, const Boundary& low, const Boundary& high, double alpha, double k)
        : rows(a.size())
    {
        for (int i=0; i<a.size(); ++i) {
            Row& r=rows[i];
            const long double scale=static_cast<long double>(alpha)/a.width(i);
            if (i==0 || i==a.size()-1) {
                const auto& face=i==0 ? low : high;
                if (const auto* d=std::get_if<Dirichlet>(&face)) {
                    r.fixed=checked_coefficient(d->temperature);
                    continue;
                }
                if (const auto* n=std::get_if<NormalGradient>(&face)) {
                    r.source=checked_coefficient(scale*n->g);
                } else {
                    const auto c=std::get<Convection>(face);
                    if (!(c.h>=0)) throw std::invalid_argument("expected nonnegative h");
                    r.cooling=checked_coefficient(scale*c.h/k);
                    r.ambient=checked_coefficient(c.ambient);
                }
            }
            if (i>0) r.minus=checked_coefficient(scale/a.spacing(i-1));
            if (i<a.size()-1) r.plus=checked_coefficient(scale/a.spacing(i));
            maximum=std::max(maximum,r.loss(1));
        }
    }

    long double max_weight(double dt) const
    {
        long double result=0;
        for (const auto& r : rows)
            result=std::max(result,r.loss(dt));
        return result;
    }

    void scale(double dt)
    {
        for (auto& r : rows) r.scale(dt);
    }
};

struct Stencil {
    Line x, y;
    double limit;

    Stencil(const RectilinearGrid& grid, double alpha, double k, const Mixed& bc)
        : x(grid.x,bc.left,bc.right,alpha,k), y(grid.y,bc.bottom,bc.top,alpha,k)
    {
        for (const Row* a : {&x.rows.front(),&x.rows.back()})
            for (const Row* b : {&y.rows.front(),&y.rows.back()})
                if (a->fixed && b->fixed && a->fixed!=b->fixed)
                    throw std::invalid_argument("conflicting Dirichlet values at a corner");

        // The free nodes are a Cartesian product. The two worst rates can coincide.
        const long double bound=1/(x.maximum+y.maximum);
        limit=checked_coefficient(bound);
        if (limit>bound) limit=std::nextafter(limit,0.);
        // Also enforce the bound for the rounded weights used in the sweep.
        while (limit>0 && x.max_weight(limit)+y.max_weight(limit)>1)
            limit=std::nextafter(limit,0.);
        if (limit<=0) throw std::invalid_argument("unrepresentable stability limit");
    }
};

Stencil prepare(const RectilinearGrid& grid, double alpha, double k, const Mixed& bc)
{
    if (grid.x.size()<3 || grid.y.size()<3)
        throw std::invalid_argument("empty grid axis");
    if (!(alpha>0 && k>0 && std::isfinite(alpha) && std::isfinite(k)))
        throw std::invalid_argument("expected positive finite alpha and k");
    return Stencil(grid,alpha,k,bc);
}
} // namespace

double nonuniform_dt_limit(const RectilinearGrid& grid, double alpha, double k, const Mixed& bc)
{
    return prepare(grid,alpha,k,bc).limit;
}

detail::NonuniformStep::NonuniformStep(int cols, int rows, int steps, double alpha, double k,
                                       double dt, const RectilinearGrid& grid, const Mixed& bc)
    : stride(cols)
{
    if (cols!=grid.x.size() || rows!=grid.y.size())
        throw std::invalid_argument("field and grid dimensions differ");
    auto stencil=prepare(grid,alpha,k,bc);
    if (steps<0 || !(dt>0 && dt<=stencil.limit))
        throw std::invalid_argument("expected steps >= 0 and 0 < dt <= nonuniform limit");
    stencil.x.scale(dt);
    stencil.y.scale(dt);
    x=std::move(stencil.x.rows);
    y=std::move(stencil.y.rows);
#ifdef HEAT2D_NONUNIFORM_PACKED
    minus_x.reserve(cols);
    plus_x.reserve(cols);
    for (const auto& r : x) {
        minus_x.push_back(r.minus);
        plus_x.push_back(r.plus);
    }
#endif
}

void detail::NonuniformStep::project(double* data, int first, int owned) const
{
    for (int j=0; j<owned; ++j) {
        double* row=data+static_cast<std::size_t>(j)*stride;
        if (y[first+j].fixed) std::fill_n(row,stride,*y[first+j].fixed);
        if (x.front().fixed) row[0]=*x.front().fixed;
        if (x.back().fixed) row[stride-1]=*x.back().fixed;
    }
}

bool detail::NonuniformStep::row(const double* old, double* out, int global_j) const noexcept
{
    const auto& vertical=y[global_j];
    bool valid=true;
#ifdef HEAT2D_NONUNIFORM_PACKED
    if (global_j>0 && global_j+1<static_cast<int>(y.size()) &&
        interior(old,out,stride,minus_x.data(),plus_x.data(),vertical.minus,vertical.plus)) {
        for (int i : {0,stride-1})
            out[i]=x[i].fixed ? *x[i].fixed : nonuniform_update(old+i,stride,x[i],vertical,valid);
        return valid;
    }
    // A non-finite intermediate may have a finite long double result.
    // Replay the whole row from the untouched input using the scalar path.
#endif
    for (int i=0; i<stride; ++i) {
        if (vertical.fixed) out[i]=*vertical.fixed;
        else if (x[i].fixed) out[i]=*x[i].fixed;
        else out[i]=nonuniform_update(old+i,stride,x[i],vertical,valid);
    }
    return valid;
}

void advance_nonuniform(Field& field, int steps, double alpha, double k, double dt,
                        const RectilinearGrid& grid, const Mixed& bc, NonuniformProfile* profile)
{
    using Clock=std::chrono::steady_clock;
    const auto start=profile ? Clock::now() : Clock::time_point{};
    const int nx=field.cols(), ny=field.rows();
    const detail::NonuniformStep kernel(nx,ny,steps,alpha,k,dt,grid,bc);
    kernel.project(field.exchange_data(),0,ny);
    const auto ready=profile ? Clock::now() : Clock::time_point{};
    for (int step=0; step<steps; ++step) {
        for (int j=0; j<ny; ++j) {
            const auto offset=static_cast<std::size_t>(j)*nx;
            if (!kernel.row(field.current()+offset,field.next()+offset,j))
                throw std::overflow_error("non-finite or out-of-range temperature");
        }
        field.swap_buffers();
    }
    if (profile) {
        *profile={};
        profile->setup=std::chrono::duration<double>(ready-start).count();
        profile->compute=std::chrono::duration<double>(Clock::now()-ready).count();
    }
}
} // namespace heat2d
