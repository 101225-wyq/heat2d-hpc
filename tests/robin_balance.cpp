#include "heat2d/robin.hpp"
#include "check.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using namespace heat2d;
constexpr double alpha=0.5, k=2, dx=0.25, dy=0.125;
constexpr int nx=6, ny=4;
constexpr double weight(int i, int n) { return i==0 || i==n ? 0.5 : 1; }

// Energy per unit depth, using the actual half/quarter volumes of
// boundary and corner nodes. k/alpha is volumetric heat capacity.
long double energy(const Field& f)
{
    long double total=0;
    for (int j=0; j<=ny; ++j)
        for (int i=0; i<=nx; ++i)
            total += weight(i,nx)*weight(j,ny)*f.at(i,j);
    return total*dx*dy*k/alpha;
}

long double outward(const Field& f, Robin bc)
{
    long double power=0;
    const auto flux = [](double wall, Convection c) { return c.h*(wall-c.ambient); };
    for (int j=0; j<=ny; ++j)
        power += dy*weight(j,ny)*(flux(f.at(0,j),bc.left)+flux(f.at(nx,j),bc.right));
    for (int i=0; i<=nx; ++i)
        power += dx*weight(i,nx)*(flux(f.at(i,0),bc.bottom)+flux(f.at(i,ny),bc.top));
    return power;
}

void run(const char* label, Robin bc, double expected_limit)
{
    const double dt = robin_dt_limit(alpha,k,dx,dy,bc);
    CHECK(std::abs(dt-expected_limit)<1e-15);
    Field f(nx+1,ny+1);
    for (int j=0; j<=ny; ++j)
        for (int i=0; i<=nx; ++i)
            f.exchange_data()[j*(nx+1)+i] = 20+0.5*i+0.25*j*j;
    constexpr int steps=200;
    const long double initial = energy(f);
    long double exchanged=0, worst=0, cumulative=0;
    for (int i=0; i<steps; ++i) {
        const long double before=energy(f), loss=dt*outward(f,bc);
        advance_robin(f,1,alpha,k,dt,dx,dy,bc);
        const long double after=energy(f);
        exchanged += loss;
        const long double residual=std::abs(after-before+loss);
        const long double drift=std::abs(after-initial+exchanged);
        CHECK(residual<1e-12L && drift<1e-11L);
        worst = std::max(worst,residual);
        cumulative = std::max(cumulative,drift);
    }
    std::cout << label << ',' << steps << ',' << dt << ',' << initial << ','
              << energy(f) << ',' << exchanged << ',' << worst << ',' << cumulative << '\n';
}
}

int main()
{
    std::cout << "case,steps,dt,initial,final,outward_integral,max_step_error,max_cumulative_error\n"
              << std::setprecision(17);
    run("insulated",{},1.0/80);
    run("asymmetric",{{1,80},{6,5},{3,15},{2,50}},1.0/104);
    run("strong",{{0,0},{100,0},{0,0},{50,0}},1.0/480);
}
