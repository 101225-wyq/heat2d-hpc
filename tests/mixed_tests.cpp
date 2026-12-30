#include "heat2d/mixed.hpp"
#include "heat2d/neumann.hpp"
#include "heat2d/solver.hpp"
#include "check.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace {
using namespace heat2d;
constexpr double alpha=0.5, k=2, dx=0.5, dy=0.25, tol=1e-12;
constexpr double inf=std::numeric_limits<double>::infinity();
constexpr double nan_value=std::numeric_limits<double>::quiet_NaN();

void reject_unchanged(Mixed bc, double dt, int steps=1, double a=alpha,
                      double conductivity=k, double x=dx, double y=dy)
{
    Field f(7,4);
    std::fill_n(f.exchange_data(),28,20.);
    std::fill_n(f.next(),28,-9.);
    must_throw<std::invalid_argument>([&] {
        advance_mixed(f,steps,a,conductivity,dt,x,y,bc);
    });
    for (int p=0; p<28; ++p) {
        CHECK(f.current()[p]==20);
        CHECK(f.next()[p]==-9);
    }
}

void corners()
{
    for (int corner=0; corner<4; ++corner) {
        Mixed bc{Dirichlet{40},NormalGradient{-2},Convection{6,4},NormalGradient{2}};
        if (corner&1) std::swap(bc.left,bc.right);
        if (corner&2) std::swap(bc.bottom,bc.top);
        const int fixed=(corner&1) ? 6 : 0, robin=(corner&2) ? 3 : 0;
        constexpr double limit=1./32; // inverse dt = 4 + 16 + 12
        CHECK(mixed_dt_limit(alpha,k,dx,dy,bc)==limit);
        reject_unchanged(bc,std::nextafter(limit,inf));

        for (int steps : {0,1,2,17}) {
            Field f(7,4);
            std::fill_n(f.exchange_data(),28,20.);
            std::fill_n(f.next(),28,-9.);
            advance_mixed(f,steps,alpha,k,limit,dx,dy,bc);
            for (int j=0; j<4; ++j) {
                CHECK(f.at(fixed,j)==40); // D-R and D-N
                if (steps) CHECK(f.next()[7*j+fixed]==40);
            }
            if (!steps) {
                for (int p=0; p<28; ++p) {
                    CHECK(f.current()[p]==(p%7==fixed ? 40 : 20));
                    CHECK(f.next()[p]==-9);
                }
            } else if (steps==1) {
                // r_x=1/16, r_y=1/4. Project before reading the first stencil.
                CHECK(f.at(fixed ? 5 : 1,1)==21.25);
                CHECK(f.at(6-fixed,robin)==20-0.125-6); // N-R
                CHECK(f.at(6-fixed,3-robin)==20-0.125+0.25); // N-N
            }
        }
        (corner&2 ? bc.top : bc.bottom)=Dirichlet{41};
        must_throw<std::invalid_argument>([&] { mixed_dt_limit(alpha,k,dx,dy,bc); });
        reject_unchanged(bc,limit,0);
        reject_unchanged(bc,limit);
    }
}

void discrete_steady_state()
{
    // Unit spacing, h/k=1. Subtract 20. Rows are (0,7,6), (0,0,0),
    // (0,-7,-6). Bottom residuals: 6-4*7+2*11=0, 2*7-6*6+2*11=0.
    const Mixed bc{Dirichlet{20},Convection{2,20},NormalGradient{11},NormalGradient{-11}};
    Field f(3,3);
    const double exact[]={20,27,26,20,20,20,20,13,14};
    std::copy_n(exact,9,f.exchange_data());
    advance_mixed(f,25,1,k,0.125,1,1,bc);
    for (int p=0; p<9; ++p) {
        CHECK(std::abs(f.current()[p]-exact[p])<tol);
        CHECK(std::abs(f.next()[p]-exact[p])<tol);
    }
}

void single_type_limits()
{
    constexpr double dt=1./64;
    Field initial(6,5);
    initial.set_inside(1,1,3);
    initial.set_inside(3,2,-1);
    const auto compare=[&](Mixed bc, Field& reference) {
        Field f=initial;
        advance_mixed(f,13,alpha,k,dt,dx,dy,bc);
        CHECK(max_difference(f,reference)<tol);
        for (int p=0; p<30; ++p)
            CHECK(std::abs(f.next()[p]-reference.next()[p])<tol);
    };
    Field d=initial, n=initial, r=initial;
    const Dirichlet zero{0};
    advance(d,Diffusion(alpha,dt,dx,dy),13);
    compare({zero,zero,zero,zero},d);
    advance_neumann(n,13,alpha,dt,dx,dy,{1,-2,3,-4});
    compare({NormalGradient{1},NormalGradient{-2},NormalGradient{3},NormalGradient{-4}},n);
    const Robin walls{{2,5},{0,-5},{6,10},{3,2}};
    advance_robin(r,13,alpha,k,dt,dx,dy,walls);
    compare({walls.left,walls.right,walls.bottom,walls.top},r);

    // Unequal opposite Dirichlet walls do not share a corner.
    const Mixed slab{Dirichlet{40},Dirichlet{30},NormalGradient{0},Convection{0,90}};
    Field linear(6,5);
    for (int p=0; p<30; ++p) linear.exchange_data()[p]=40-2*(p%6);
    advance_mixed(linear,12,alpha,k,dt,dx,dy,slab);
    for (int p=0; p<30; ++p) CHECK(linear.current()[p]==40-2*(p%6));
}

void invalid_inputs()
{
    const Mixed bc{Dirichlet{40},Convection{1,3},NormalGradient{-1},NormalGradient{0}};
    constexpr double dt=1./64;
    reject_unchanged(bc,dt,-1);
    const auto reject_model=[&](double a, double c, double x, double y) {
        must_throw<std::invalid_argument>([&] { mixed_dt_limit(a,c,x,y,bc); });
        reject_unchanged(bc,dt,1,a,c,x,y);
    };
    for (double v : {0.,-1.,inf,nan_value}) {
        reject_unchanged(bc,v);
        reject_model(v,k,dx,dy);
        reject_model(alpha,v,dx,dy);
        reject_model(alpha,k,v,dy);
        reject_model(alpha,k,dx,v);
    }
    const Boundary invalid[]={Dirichlet{nan_value},NormalGradient{inf},Convection{-1,2},
                              Convection{nan_value,2},Convection{0,inf}};
    for (Boundary face : invalid) {
        Mixed bad=bc;
        bad.right=face;
        must_throw<std::invalid_argument>([&] { mixed_dt_limit(alpha,k,dx,dy,bad); });
        reject_unchanged(bad,dt);
    }
}
}

int main()
{
    corners();
    discrete_steady_state();
    single_type_limits();
    invalid_inputs();
}
