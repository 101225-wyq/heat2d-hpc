#include "tile_preconditioner.hpp"
#include "transient_selection.hpp"
#include "variable_tile_preconditioner.hpp"
#include <optional>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace heat2d {
namespace {
using Vector=std::vector<double>;
using detail::ImplicitSystem;

double finite(long double value)
{
    if (!(std::abs(value)<=std::numeric_limits<double>::max()))
        throw std::overflow_error("implicit solve produced an out-of-range value");
    const double result=static_cast<double>(value);
    if (value!=0 && result==0)
        throw std::overflow_error("implicit solve underflow");
    return result;
}

long double dot(const Vector& x, const Vector& y)
{
    long double result=0;
    for (std::size_t i=0; i<x.size(); ++i)
        result+=static_cast<long double>(x[i])*y[i];
    if (!std::isfinite(result)) throw std::overflow_error("implicit dot product overflow");
    return result;
}

long double product(const ImplicitSystem& a, std::size_t i, const Vector& x)
{
    long double sum=0;
    for (auto t=a.offsets[i]; t<a.offsets[i+1]; ++t)
        sum+=static_cast<long double>(a.values[t])*x[a.columns[t]];
    return sum;
}

class LineFactor {
    std::vector<long double> lower, pivot, column_work;
public:
    LineFactor(const ImplicitSystem& a, std::size_t cols, bool vertical)
    {
        // Prescribing complete sides leaves a rectangle of free nodes. Its
        // width counts unknowns, whereas the original node stride is cols.
        const std::size_t node_stride=vertical ? cols : 1;
        std::size_t stride=1;
        if (vertical) {
            while (stride<a.nodes.size() && a.nodes[stride]/cols==a.nodes.front()/cols)
                ++stride;
            if (a.nodes.size()%stride) throw std::logic_error("nonrectangular free grid");
            column_work.resize(stride);
        }
        // Factor the tridiagonal principal blocks once as L D L^T. Retain
        // the full diagonal, including losses to neighbours outside the line.
        lower.resize(a.nodes.size());
        pivot.resize(a.nodes.size());
        for (std::size_t i=0; i<a.nodes.size(); ++i) {
            pivot[i]=a.diagonal[i];
            // Require both the correct physical offset and a real CSR edge.
            if (i>=stride && a.nodes[i]-a.nodes[i-stride]==node_stride) {
                for (auto t=a.offsets[i]; t<a.offsets[i+1]; ++t) {
                    if (a.columns[t]!=i-stride) continue;
                    lower[i]=a.values[t]/pivot[i-stride];
                    pivot[i]-=lower[i]*a.values[t];
                    break;
                }
            }
            if (!(pivot[i]>0 && std::isfinite(pivot[i])))
                throw std::runtime_error("invalid line LDL pivot");
        }
    }

    void apply(const Vector& r, Vector& z)
    {
        if (!column_work.empty()) {
            // Advance all columns together, reading each row contiguously.
            // Keep one long-double forward value per column, as for line_x.
            const auto stride=column_work.size();
            std::fill(column_work.begin(),column_work.end(),0.L);
            for (std::size_t row=0; row<r.size(); row+=stride) {
                for (std::size_t c=0; c<stride; ++c) {
                    const auto i=row+c;
                    column_work[c]=r[i]-lower[i]*column_work[c];
                    z[i]=finite(column_work[c]/pivot[i]);
                }
            }
            for (std::size_t i=r.size(); i>stride; --i)
                z[i-1-stride]=finite(z[i-1-stride]-lower[i-1]*z[i-1]);
            return;
        }
        // At the start of each new block lower[i] is zero.
        long double forward=0;
        for (std::size_t i=0; i<r.size(); ++i) {
            forward=r[i]-lower[i]*forward;
            z[i]=finite(forward/pivot[i]);
        }
        long double correction=0;
        for (std::size_t i=r.size(); i>0; --i) {
            z[i-1]=finite(z[i-1]-correction);
            correction=lower[i-1]*z[i-1];
        }
    }
};

// Allocate once per advance and reuse the previous temperature as a warm start.
struct Pcg {
    const ImplicitSystem& a;
    const Preconditioner kind;
    Vector b, x, r, z, p, ap;
    std::optional<LineFactor> first, second;
    std::optional<detail::TilePreconditioner> tiles;
    std::optional<detail::VariableTilePreconditioner> variable;
    Vector defect;

    Pcg(const ImplicitSystem& system, Preconditioner method, std::size_t cols,
        const detail::CutWeights* shared)
        : a(system), kind(method), b(a.nodes.size()), x(b.size()), r(b.size()),
          z(kind==Preconditioner::none ? 0 : b.size()), p(b.size()), ap(b.size())
    {
        if (kind==Preconditioner::none || kind==Preconditioner::jacobi) return;
        if (kind==Preconditioner::block_var) {
            variable.emplace(a,cols,shared);
            return;
        }
        if (kind==Preconditioner::block_xy || kind==Preconditioner::block_auto) {
            tiles.emplace(a,cols,kind==Preconditioner::block_auto,shared);
            return;
        }
        const bool symmetric=kind==Preconditioner::line_xyx || kind==Preconditioner::line_yxy;
        const bool combined=symmetric || kind==Preconditioner::line_add;
        if (!combined && kind!=Preconditioner::line_x && kind!=Preconditioner::line_y)
            throw std::invalid_argument("invalid preconditioner");
        const bool vertical=kind==Preconditioner::line_y || kind==Preconditioner::line_yxy;
        first.emplace(a,cols,vertical);
        if (combined) second.emplace(a,cols,!vertical);
        if (symmetric) defect.resize(b.size());
    }

    // ap is scratch until the next A*p. Never overwrite the true PCG r or p.
    void correct(LineFactor& line)
    {
        for (std::size_t i=0; i<r.size(); ++i) defect[i]=finite(r[i]-product(a,i,z));
        line.apply(defect,ap);
        for (std::size_t i=0; i<r.size(); ++i)
            z[i]=finite(static_cast<long double>(z[i])+ap[i]);
    }

    const Vector& precondition()
    {
        if (kind==Preconditioner::none) return r;
        if (kind==Preconditioner::jacobi) {
            for (std::size_t i=0; i<b.size(); ++i)
                z[i]=finite(static_cast<long double>(r[i])/a.diagonal[i]);
            return z;
        }
        if (variable) {
            variable->apply(r,z);
            return z;
        }
        if (tiles) {
            tiles->apply(r,z);
            return z;
        }
        first->apply(r,z);
        if (!second) return z;
        if (kind==Preconditioner::line_add) {
            second->apply(r,ap);
            for (std::size_t i=0; i<r.size(); ++i)
                z[i]=finite(.5L*(static_cast<long double>(z[i])+ap[i]));
        } else {
            // A two-pass XY product need not be symmetric. The return sweep
            // gives 2X-XAX+(I-XA)Y(I-AX), with X,Y the inverse line blocks.
            correct(*second);
            correct(*first);
        }
        return z;
    }

    long double residual()
    {
        for (std::size_t i=0; i<b.size(); ++i) r[i]=finite(b[i]-product(a,i,x));
        return std::sqrt(dot(r,r));
    }

    std::pair<int,double> solve(const double* old, ImplicitOptions options, int step)
    {
        for (std::size_t i=0; i<b.size(); ++i) {
            x[i]=old[a.nodes[i]];
            b[i]=finite(static_cast<long double>(a.mass[i])*x[i]+a.forcing[i]);
        }
        const long double norm=std::sqrt(dot(b,b));
        if (norm==0) {
            std::fill(x.begin(),x.end(),0.);
            return {0,0.};
        }
        const long double target=norm*options.relative_tolerance;
        long double error=residual();
        // A small but nonzero defect may represent real heat input. Accepting
        // the unchanged guess would repeat the same defect on every step.
        if (error==0) return {0,0.};
        long double previous=0;
        for (int k=0; k<options.max_iterations; ++k) {
            const auto& direction=precondition();
            const long double rho=dot(r,direction);
            if (!(rho>0)) throw std::runtime_error("nonpositive preconditioned residual product");
            const long double beta=previous ? rho/previous : 0;
            for (std::size_t i=0; i<b.size(); ++i) p[i]=finite(direction[i]+beta*p[i]);
            for (std::size_t i=0; i<b.size(); ++i) ap[i]=finite(product(a,i,p));
            const long double curvature=dot(p,ap);
            if (!(curvature>0)) throw std::runtime_error("PCG nonpositive curvature");
            const long double alpha=rho/curvature;
            for (std::size_t i=0; i<b.size(); ++i) {
                x[i]=finite(x[i]+alpha*p[i]);
                r[i]=finite(r[i]-alpha*ap[i]);
            }
            previous=rho;
            if (options.trace) {
                // Avoid changing the recurrence, including the restart test.
                for (std::size_t i=0; i<r.size(); ++i) ap[i]=finite(b[i]-product(a,i,x));
                options.trace->push_back({step,k+1,static_cast<double>(std::sqrt(dot(ap,ap))/norm)});
            }
            if (std::sqrt(dot(r,r))<=target || k+1==options.max_iterations) {
                // Rebuild b-Ax before committing. If recurrence drift caused
                // premature convergence, restart CG from the true residual.
                error=residual();
                if (error<=target) return {k+1,static_cast<double>(error/norm)};
                previous=0;
            }
        }
        throw std::runtime_error("PCG did not converge at step "+std::to_string(step)+
                                 " in "+std::to_string(options.max_iterations)+" iterations");
    }
};
} // namespace

ImplicitReport advance_implicit(Field& field, int steps, double dt, const RectilinearGrid& grid,
                                const MaterialMap& materials, const Mixed& bc, ImplicitOptions options)
{
    if (options.history) options.history->clear();
    if (options.trace) options.trace->clear();
    if (field.cols()!=grid.x.size() || field.rows()!=grid.y.size())
        throw std::invalid_argument("field and grid dimensions differ");
    if (steps<0 || options.max_iterations<1 ||
        !(options.relative_tolerance>0 && options.relative_tolerance<1))
        throw std::invalid_argument("expected nonnegative steps, 0 < rtol < 1 and positive iteration limit");
    const auto a=detail::assemble_implicit(grid,materials,bc,dt);
    for (auto node : a.nodes)
        if (!std::isfinite(field.current()[node]))
            throw std::invalid_argument("expected finite initial temperature");
    ImplicitReport report{a.nodes.size(),a.values.size()};
    report.chosen=options.preconditioner;
    std::optional<detail::CutWeights> cuts;
    const bool legacy=options.preconditioner==Preconditioner::adaptive_v1;
    if (legacy || options.preconditioner==Preconditioner::adaptive ||
        options.preconditioner==Preconditioner::sweep_cost ||
        options.preconditioner==Preconditioner::sweep_geometry ||
        options.preconditioner==Preconditioner::sweep_transient) {
        using Clock=std::chrono::steady_clock;
        using std::chrono::duration_cast;
        using std::chrono::nanoseconds;
        const auto start=Clock::now();
        cuts.emplace(a,field.cols());
        const auto ready=Clock::now();
        const bool transient=options.preconditioner==Preconditioner::sweep_transient;
        detail::select_preconditioner(*cuts,report,transient ? Preconditioner::sweep_geometry : options.preconditioner);
        if (transient)
            detail::adjust_transient(report,a,grid,materials,bc,field.current(),steps,dt,options.relative_tolerance);
        const auto stop=Clock::now();
        report.selection_ns=duration_cast<nanoseconds>(stop-start).count();
        report.decision_ns=duration_cast<nanoseconds>(stop-ready).count();
    }
    Pcg solver(a,report.chosen,field.cols(),cuts ? &*cuts : nullptr);
    cuts.reset();
    if (options.history) options.history->reserve(steps);
    auto project=[&](double* layer) {
        for (const auto& [node,value] : a.fixed) layer[node]=value;
    };
    if (!steps) project(field.exchange_data());
    const auto* probe=options.probe;
    if (probe && probe->ready) probe->ready(probe->context);
    for (int t=0; t<steps; ++t) {
        const auto [iterations,error]=solver.solve(field.current(),options,t+1);
        report.iterations+=iterations;
        report.max_iterations=std::max(report.max_iterations,iterations);
        report.max_relative_residual=std::max(report.max_relative_residual,error);
        auto* next=field.next();
        // Fixed nodes are eliminated. Delay even the initial projection until
        // convergence so failure leaves both buffers at the last accepted step.
        if (!t) project(field.exchange_data());
        project(next);
        for (std::size_t i=0; i<a.nodes.size(); ++i) next[a.nodes[i]]=solver.x[i];
        field.swap_buffers();
        if (options.history) options.history->push_back({iterations,error});
        if (probe && probe->step) probe->step(probe->context,field,t+1);
    }
    return report;
}
} // namespace heat2d
