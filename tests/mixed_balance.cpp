#include "mixed_heat.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace {
using namespace mixed_test;

void run(const char* name, Mixed bc, int direction=0)
{
    const double dt=mixed_dt_limit(alpha,k,dx,dy,bc);
    Field f(nx+1,ny+1);
    for (int j=0; j<=ny; ++j)
        for (int i=0; i<=nx; ++i)
            f.exchange_data()[j*(nx+1)+i] = direction
                ? (direction>0 ? 40 : 32)-direction*4*i*dx : 20+0.5*i+0.25*j*j;
    advance_mixed(f,0,alpha,k,dt,dx,dy,bc);
    const long double initial=energy(f);
    long double worst=0, cumulative=0;
    Heat sums;
    for (int s=0; s<steps; ++s) {
        const auto before=energy(f);
        const auto q=power(f,bc);
        if (direction) {
            // L=1.5, total resistance per area=1, area=0.5, |delta T|=8.
            CHECK(std::abs(q.prescribed+4*direction)<1e-12);
            CHECK(std::abs(q.convection-4*direction)<1e-12);
        }
        sums.prescribed += dt*q.prescribed;
        sums.gradient += dt*q.gradient;
        sums.convection += dt*q.convection;
        sums.corner += dt*q.corner;
        advance_mixed(f,1,alpha,k,dt,dx,dy,bc);
        const auto after=energy(f);
        const auto residual=std::abs(after-before+dt*q.total());
        const auto drift=std::abs(after-initial+sums.total());
        CHECK(residual<1e-12L && drift<1e-11L);
        worst=std::max(worst,residual);
        cumulative=std::max(cumulative,drift);
    }
    if (!direction) CHECK(std::abs(sums.corner)>1e-3L);
    std::cout << name << ',' << steps << ',' << dt << ',' << initial << ',' << energy(f)
              << ',' << sums.prescribed << ',' << sums.gradient << ',' << sums.convection
              << ',' << sums.corner << ',' << worst << ',' << cumulative << '\n';
}
} // namespace

int main()
{
    std::cout << "case,steps,dt,initial,final,out_D,out_N,out_R,natural_at_fixed,max_step_error,max_cumulative_error\n"
              << std::setprecision(17);
    run("hot_left",{Dirichlet{40},Convection{4,32},{},{}},1);
    run("cold_left",{Dirichlet{32},Convection{4,40},{},{}},-1);
    for (const auto& test : transient) run(test.name,test.bc);
}
