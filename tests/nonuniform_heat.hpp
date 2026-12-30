#pragma once
#include "heat2d/nonuniform.hpp"
#include "check.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

namespace audit {
// Independent finite-volume audit of consecutive gathered time layers.
// All external powers are positive outwards. A cut contributes to both
// adjoining slabs with opposite signs, never to the external power.
struct HeatAudit {
    long double node=0, slab=0, step=0, cumulative=0, interface_heat=0;

    HeatAudit(const heat2d::RectilinearGrid& grid, double alpha, double k,
              const heat2d::Mixed& bc, int partitions)
        : x(grid.x), y(grid.y), walls(bc), conductivity(k), capacity(conductivity/alpha),
          owner(grid.y.size())
    {
        CHECK(alpha>0 && k>0 && std::isfinite(alpha) && std::isfinite(k));
        const int rows=grid.y.size();
        CHECK(partitions>=1 && partitions<=rows);
        int j=0;
        for (int r=0; r<partitions; ++r)
            for (int n=rows/partitions+(r<rows%partitions); n>0; --n)
                owner[j++]=r;
    }

    void observe(const heat2d::Field& after, double dt)
    {
        const int cols=after.cols(), rows=after.rows();
        CHECK(dt>0 && std::isfinite(dt));
        CHECK(x.width.size()==static_cast<std::size_t>(cols));
        CHECK(y.width.size()==static_cast<std::size_t>(rows));
        const double* old=after.next();
        std::vector<long double> drift(owner.back()+1);
        long double before=0, now=0, external=0;
        for (int j=0; j<rows; ++j) {
            const int rank=owner[j];
            for (int i=0; i<cols; ++i) {
                const auto p=static_cast<std::size_t>(j)*cols+i;
                const long double t=old[p], u=after.current()[p];
                CHECK(std::isfinite(t) && std::isfinite(u));
                const auto mass=capacity*x.width[i]*y.width[j];
                before+=mass*t;
                now+=mass*u;

                long double links=0, surface=0;
                if (i>0) links+=conductivity*y.width[j]*(t-old[p-1])/x.gap[i-1];
                if (i+1<cols) links+=conductivity*y.width[j]*(t-old[p+1])/x.gap[i];
                if (j>0) links+=conductivity*x.width[i]*(t-old[p-cols])/y.gap[j-1];
                if (j+1<rows) {
                    const auto flow=conductivity*x.width[i]*(t-old[p+cols])/y.gap[j];
                    links+=flow;
                    if (rank!=owner[j+1]) {
                        drift[rank]+=dt*flow;
                        drift[owner[j+1]]-=dt*flow;
                        interface_heat+=dt*std::abs(flow);
                    }
                }

                bool fixed=false;
                const auto face=[&](const heat2d::Boundary& side, long double area) {
                    if (auto d=std::get_if<heat2d::Dirichlet>(&side)) {
                        CHECK(t==d->temperature && u==d->temperature);
                        fixed=true;
                    } else if (auto n=std::get_if<heat2d::NormalGradient>(&side)) {
                        surface-=area*conductivity*n->g;
                    } else {
                        const auto r=std::get<heat2d::Convection>(side);
                        surface+=area*r.h*(t-r.ambient);
                    }
                };
                if (i==0) face(walls.left,y.width[j]);
                if (i==cols-1) face(walls.right,y.width[j]);
                if (j==0) face(walls.bottom,x.width[i]);
                if (j==rows-1) face(walls.top,x.width[i]);
                // A thermostat balances all old-layer links and any natural
                // half face incident at its corner.
                if (fixed) surface-=links+surface;
                external+=surface;
                drift[rank]+=mass*(u-t)+dt*surface;
                record(node,mass*(u-t)+dt*(links+surface));
            }
        }
        for (auto residual : drift) record(slab,residual);
        record(step,now-before+dt*external);
        if (first) {
            initial=before;
            first=false;
        }
        released+=dt*external;
        record(cumulative,now-initial+released);
        CHECK(std::isfinite(interface_heat));
    }

private:
    struct Geometry {
        std::vector<long double> width, gap;
        explicit Geometry(const heat2d::Axis& a) : width(a.size()), gap(a.size()-1)
        {
            // Rebuild each dual cell from the midpoint of its bounding links.
            long double left=a.node(0);
            for (int i=0; i<a.size(); ++i) {
                const long double center=a.node(i);
                const bool last=i+1==a.size();
                const auto right=last ? center : (center+a.node(i+1))/2;
                width[i]=right-left;
                if (!last) gap[i]=a.node(i+1)-center;
                left=right;
            }
        }
    };

    static void record(long double& worst, long double residual)
    {
        CHECK(std::isfinite(residual));
        worst=std::max(worst,std::abs(residual));
    }

    Geometry x, y;
    heat2d::Mixed walls;
    long double conductivity, capacity;
    std::vector<int> owner;
    bool first=true;
    long double initial=0, released=0;
};
} // namespace audit
