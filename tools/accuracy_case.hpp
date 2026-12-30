#pragma once
#include "heat2d/material.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace accuracy {
constexpr double end_time=1./64;

struct Problem {
    heat2d::RectilinearGrid grid;
    heat2d::MaterialMap map;
    heat2d::Mixed bc{};
    heat2d::Field initial;

    explicit Problem(int nx, int ny, int ratio, int ratio_y=1, bool transpose=false)
        : Problem({clustered(nx,ratio),clustered(ny,ratio_y)},transpose,false) {}

    Problem(heat2d::RectilinearGrid mesh, bool transpose, bool rotate, std::string_view mode="mix")
        : grid(std::move(mesh)),
          map(static_cast<std::size_t>(grid.x.size())*grid.y.size(),{1,1,.25}),
          initial(grid.x.size(),grid.y.size())
    {
        if (mode!="mix" && mode!="smooth" && mode!="x" && mode!="y" &&
            mode!="tilt-x" && mode!="tilt-y") throw std::invalid_argument("unknown initial temperature mode");
        sample(initial.exchange_data(),0,transpose,rotate,mode);
        target.resize(map.size());
        sample(target.data(),end_time,transpose,rotate,mode);
    }

    double error(const heat2d::Field& f) const
    {
        if (f.cols()!=grid.x.size() || f.rows()!=grid.y.size())
            throw std::invalid_argument("unexpected field shape for temperature comparison");
        double peak=0;
        for (std::size_t p=0; p<target.size(); ++p) {
            const double difference=std::abs(f.current()[p]-target[p]);
            if (!std::isfinite(difference)) throw std::runtime_error("non-finite temperature error");
            peak=std::max(peak,difference);
        }
        return peak;
    }

private:
    std::vector<double> target;

    static heat2d::Axis clustered(int n, int ratio)
    {
        if (n<2 || n==std::numeric_limits<int>::max() || ratio<1)
            throw std::invalid_argument("expected nx >= 2 and a positive refinement ratio");
        if (ratio==1) return heat2d::Axis::stretched(n,1,0);
        const double first=1./n/ratio;
        std::vector<double> x(n+1);
        for (int i=1; i<n; ++i) x[i]=first+(1-first)*(i-1)/(n-1);
        x[n]=1;
        return heat2d::Axis(std::move(x));
    }

    // Three insulated eigenmodes and an independently checkable mean heat input.
    void sample(double* values, double t, bool transpose, bool rotate, std::string_view mode) const
    {
        const double pi=std::acos(-1.);
        const double a=std::exp(-2*pi*pi*t);
        const double b=.10*std::exp(-13*pi*pi*t);
        const double c=.05*std::exp(-4*pi*pi*t);
        for (int j=0; j<grid.y.size(); ++j) {
            const double y=pi*(rotate ? 1-grid.y.node(j) : grid.y.node(j));
            for (int i=0; i<grid.x.size(); ++i) {
                const double x=pi*(rotate ? 1-grid.x.node(i) : grid.x.node(i));
                const double u=transpose ? y : x, v=transpose ? x : y;
                const double base=1+.25*t;
                const double smooth=base+a*std::cos(u)*std::cos(v);
                if (mode=="mix") *values++=smooth+b*std::cos(3*u)*std::cos(2*v)+c*std::cos(2*u);
                else if (mode=="smooth") *values++=smooth;
                else {
                    const bool single=mode=="x" || mode=="y";
                    const double phase=mode=="x" || mode=="tilt-x" ? u : v;
                    *values++=(single ? base : smooth)+(single ? 5*c : c)*std::cos(2*phase);
                }
            }
        }
    }
};

// Independent of the production mass, conductance and CSR arrays. Evaluate each
// shared face once and carry its outgoing energy to the adjacent control volume.
struct Audit {
    double node=0, region=0, global=0, cumulative=0;

    Audit(const Problem& problem, double dt, bool implicit)
        : cols(problem.grid.x.size()), rows(problem.grid.y.size()),
          use_new(implicit), input(.25L*dt), vertical(cols)
    {
        if (!(dt>0 && std::isfinite(dt))) throw std::invalid_argument("invalid audit step");
        const auto& x=problem.grid.x;
        const auto& y=problem.grid.y;
        cells.reserve(problem.map.size());
        const auto* initial=problem.initial.current();
        for (int j=0; j<rows; ++j) {
            const Real dy=width(y,j);
            for (int i=0; i<cols; ++i) {
                const Real dx=width(x,i);
                cells.push_back({dx*dy, i+1<cols ? dt*dy/gap(x,i) : 0,
                                        j+1<rows ? dt*dx/gap(y,j) : 0});
                initial_heat+=dx*dy*(*initial++);
            }
        }
    }

    void observe(const heat2d::Field& f, int step)
    {
        if (step!=observed+1 || f.cols()!=cols || f.rows()!=rows)
            throw std::invalid_argument("nonconsecutive step or field shape mismatch in heat audit");
        const auto* now=f.current();
        const auto* old=f.next();
        const auto* face=use_new ? now : old;
        const int cut=cols/2, split=rows/2;
        Real heat=0, change[2]={}, transfer=0, bands[2]={}, across=0, worst=0;
        std::size_t p=0;
        for (int j=0; j<rows; ++j) {
            Real west=0;
            for (int i=0; i<cols; ++i, ++p) {
                const auto& c=cells[p];
                const Real center=face[p];
                const Real east=i+1<cols ? c.right*(center-face[p+1]) : 0;
                const Real north=j+1<rows ? c.up*(center-face[p+cols]) : 0;
                const Real stored=c.area*(static_cast<Real>(now[p])-old[p]-input);
                const Real residual=stored+east-west+north-vertical[i];
                if (!std::isfinite(residual)) throw std::runtime_error("non-finite nodal heat");
                worst=std::max(worst,std::abs(residual));
                heat+=c.area*now[p];
                change[i>=cut]+=stored;
                if (i+1==cut) transfer+=east;
                bands[j>=split]+=stored;
                if (j+1==split) across+=north;
                west=east;
                vertical[i]=north; // reset to zero on the upper wall
            }
        }
        record(node,worst);
        record(region,change[0]+transfer);
        record(region,change[1]-transfer);
        record(region,bands[0]+across);
        record(region,bands[1]-across);
        record(global,change[0]+change[1]);
        record(cumulative,heat-initial_heat-input*step);
        observed=step;
    }

private:
    using Real=long double;
    struct Cell { Real area, right, up; };
    int cols, rows, observed=0;
    bool use_new;
    Real input, initial_heat=0;
    std::vector<Cell> cells;
    std::vector<Real> vertical;

    static Real gap(const heat2d::Axis& a, int i)
    {
        return static_cast<Real>(a.node(i+1))-a.node(i);
    }

    static Real width(const heat2d::Axis& a, int i)
    {
        return (static_cast<Real>(a.node(std::min(i+1,a.size()-1)))-a.node(std::max(i-1,0)))/2;
    }

    static void record(double& peak, Real value)
    {
        if (!(std::abs(value)<=std::numeric_limits<double>::max()))
            throw std::runtime_error("invalid heat budget");
        peak=std::max(peak,static_cast<double>(std::abs(value)));
    }
};
} // namespace accuracy
