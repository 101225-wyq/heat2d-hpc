#include "heat2d/nonuniform.hpp"
#include "check.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <variant>
#include <vector>

namespace {
using namespace heat2d;
constexpr int cols=7, rows=5, steps=200;
constexpr double alpha=0.5, k=2;
const std::vector<double> x{0,0.08,0.31,0.44,0.91,1.25,1.5};
const std::vector<double> y{0,0.16,0.22,0.49,0.75};
using Values=std::array<long double,cols*rows>;

// Reconstruct the dual cells from physical face positions, independent of Axis.
long double width(const std::vector<double>& nodes, int i)
{
    const long double center=nodes[i];
    const auto a=i==0 ? center : (nodes[i-1]+center)/2;
    const auto b=i+1==static_cast<int>(nodes.size()) ? center : (nodes[i+1]+center)/2;
    return b-a;
}

struct Heat {
    long double prescribed=0, gradient=0, convection=0, corner=0;
    long double total() const { return prescribed+gradient+convection; }
};

// Visit each conducting link once and charge opposite powers to its endpoints.
Heat power(const Field& f, const Mixed& bc, Values& outward)
{
    Heat q;
    for (int j=0; j<rows; ++j) {
        for (int i=0; i<cols; ++i) {
            const int p=j*cols+i;
            const long double t=f.at(i,j);
            const auto link=[&](int to, long double area, long double distance) {
                const auto flow=k*area*(t-f.current()[to])/distance;
                outward[p]+=flow;
                outward[to]-=flow;
            };
            if (i+1<cols) link(p+1,width(y,j),x[i+1]-x[i]);
            if (j+1<rows) link(p+cols,width(x,i),y[j+1]-y[j]);

            bool fixed=false;
            long double natural=0;
            const auto face=[&](const Boundary& side, long double area) {
                if (auto d=std::get_if<Dirichlet>(&side)) {
                    CHECK(t==d->temperature);
                    fixed=true;
                } else if (auto n=std::get_if<NormalGradient>(&side)) {
                    const auto flow=-area*k*n->g;
                    q.gradient+=flow;
                    natural+=flow;
                } else {
                    const auto r=std::get<Convection>(side);
                    const auto flow=area*r.h*(t-r.ambient);
                    q.convection+=flow;
                    natural+=flow;
                }
            };
            if (i==0) face(bc.left,width(y,j));
            if (i==cols-1) face(bc.right,width(y,j));
            if (j==0) face(bc.bottom,width(x,i));
            if (j==rows-1) face(bc.top,width(x,i));
            outward[p]+=natural;
            // All incident links are now counted. The reservoir balances them
            // and any natural half face at this corner, using old data alone.
            if (fixed) {
                q.corner+=natural;
                q.prescribed-=outward[p];
                outward[p]=0;
            }
        }
    }
    return q;
}

long double energy(const Field& f, Values& local)
{
    long double sum=0;
    for (int j=0; j<rows; ++j)
        for (int i=0; i<cols; ++i) {
            local[j*cols+i]=(k/alpha)*width(x,i)*width(y,j)*f.at(i,j);
            sum+=local[j*cols+i];
        }
    return sum;
}

void run(const char* name, const Mixed& bc, bool fixed_corner=false)
{
    const RectilinearGrid grid{Axis(x),Axis(y)};
    const double dt=0.8*nonuniform_dt_limit(grid,alpha,k,bc);
    CHECK(std::isfinite(dt) && dt>0);
    Field f(cols,rows);
    for (int j=0; j<rows; ++j)
        for (int i=0; i<cols; ++i)
            f.exchange_data()[j*cols+i]=20+0.5*i+0.25*j*j+(3*i+7*j)%5;
    advance_nonuniform(f,0,alpha,k,dt,grid,bc);
    Values old{};
    const auto initial=energy(f,old);
    auto before=initial;
    Heat sums;
    long double node=0, worst=0, cumulative=0;
    for (int s=0; s<steps; ++s) {
        Values outward{}, next{};
        const auto q=power(f,bc,outward);
        sums.prescribed+=dt*q.prescribed;
        sums.gradient+=dt*q.gradient;
        sums.convection+=dt*q.convection;
        sums.corner+=dt*q.corner;
        advance_nonuniform(f,1,alpha,k,dt,grid,bc);
        const auto after=energy(f,next);
        for (int p=0; p<cols*rows; ++p) {
            const auto local=std::abs(next[p]-old[p]+dt*outward[p]);
            CHECK(local<1e-12L);
            node=std::max(node,local);
        }
        const auto residual=std::abs(after-before+dt*q.total());
        const auto drift=std::abs(after-initial+sums.total());
        CHECK(residual<1e-12L && drift<1e-11L);
        worst=std::max(worst,residual);
        cumulative=std::max(cumulative,drift);
        old=next;
        before=after;
    }
    CHECK(fixed_corner ? std::abs(sums.corner)>1e-3L : sums.corner==0);
    std::cout << name << ',' << steps << ',' << dt << ',' << initial << ',' << before
              << ',' << sums.prescribed << ',' << sums.gradient << ',' << sums.convection
              << ',' << sums.corner << ',' << node << ',' << worst << ',' << cumulative << '\n';
}
} // namespace

int main()
{
    std::cout << "case,steps,dt,initial,final,out_D,out_N,out_R,natural_at_fixed,"
                 "max_node_error,max_step_error,max_cumulative_error\n" << std::setprecision(17);
    run("insulated",{});
    run("NRRN",{NormalGradient{-2},Convection{8,60},Convection{3,10},NormalGradient{3}});
    run("DRNR",{Dirichlet{40},Convection{2,0},NormalGradient{4},Convection{2,10}},true);
    run("NRDN",{NormalGradient{-2},Convection{8,60},Dirichlet{10},NormalGradient{3}},true);
    run("DNDR",{Dirichlet{30},NormalGradient{-1},Dirichlet{30},Convection{25,5}},true);
}
