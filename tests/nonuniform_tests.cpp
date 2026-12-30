#include "heat2d/nonuniform.hpp"
#include "check.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {
using namespace heat2d;
constexpr double inf=std::numeric_limits<double>::infinity();
constexpr double bad=std::numeric_limits<double>::quiet_NaN();

void geometry()
{
    const Axis x({-1,-0.5,1,2});
    CHECK(x.size()==4 && x.spacing(1)==1.5);
    CHECK(x.width(0)==0.25 && x.width(1)==1 && x.width(2)==1.25 && x.width(3)==0.5);
    CHECK(Axis::stretched(2,4,0.5).node(1)==1.5);
    CHECK(Axis::stretched(2,4,-0.5).node(1)==2.5);
    must_throw<std::out_of_range>([&]{ x.node(-1); });
    must_throw<std::out_of_range>([&]{ x.width(4); });
    must_throw<std::out_of_range>([&]{ x.spacing(3); });
    must_throw<std::invalid_argument>([]{ Axis({1,2}); });
    must_throw<std::invalid_argument>([]{ Axis({0,1,1}); });
    must_throw<std::invalid_argument>([]{ Axis({0,2,1}); });
    must_throw<std::invalid_argument>([]{ Axis({0,bad,1}); });
    must_throw<std::invalid_argument>([]{ Axis({0,1,inf}); });
    must_throw<std::invalid_argument>([]{ Axis::stretched(2,1,-1); });
    must_throw<std::invalid_argument>([]{ Axis::stretched(2,1,bad); });
    must_throw<std::invalid_argument>([]{ Axis::stretched(1,1,0); });
    must_throw<std::invalid_argument>([]{ Axis::stretched(3,0,0); });
}

void uniform()
{
    constexpr double dx=0.25, dy=0.125, alpha=0.5, k=2;
    const RectilinearGrid g{Axis::stretched(8,2,0),Axis::stretched(4,0.5,0)};
    double largest=0, relative=0;
    for (int code=0; code<81; ++code) {
        const auto face=[](int id,int side)->Boundary {
            if (id%3==0) return NormalGradient{side-2.5};
            if (id%3==1) return Dirichlet{17};
            return Convection{1.25*side,5.5*side};
        };
        const Mixed bc{face(code,1),face(code/3,2),face(code/9,3),face(code/27,4)};
        const double limit=mixed_dt_limit(alpha,k,dx,dy,bc);
        const double other=nonuniform_dt_limit(g,alpha,k,bc);
        CHECK(std::abs(other/limit-1)<1e-14);
        relative=std::max(relative,std::abs(other/limit-1));
        for (int steps : {0,1,2,17,32}) {
            Field old(9,5);
            for (int p=0; p<45; ++p) {
                old.exchange_data()[p]=10+(17*p)%31;
                old.next()[p]=-1-p;
            }
            Field test=old;
            advance_mixed(old,steps,alpha,k,0.9*limit,dx,dy,bc);
            advance_nonuniform(test,steps,alpha,k,0.9*limit,g,bc);
            for (int p=0; p<45; ++p) {
                const double a=std::abs(test.current()[p]-old.current()[p]);
                const double b=std::abs(test.next()[p]-old.next()[p]);
                CHECK(a<1e-12 && b<1e-12);
                largest=std::max({largest,a,b});
            }
        }
    }
    std::cout << "uniform: 81 boundary sets x 5 step counts, max both buffers=" << largest
              << ", max relative limit difference=" << relative << '\n';
}

void stability()
{
    const RectilinearGrid g{Axis({0,0.25,1}),Axis({0,0.5,1})};
    const Mixed bc{Convection{4,0},NormalGradient{},NormalGradient{},Convection{8,0}};
    // Worst location is top-left. Per-axis rates are 32+16 and 8+16.
    const double limit=nonuniform_dt_limit(g,1,2,bc);
    CHECK(std::abs(limit-1./72)<1e-16);
    Field f(3,3);
    f.exchange_data()[6]=1;
    advance_nonuniform(f,1,1,2,limit,g,bc);
    CHECK(std::abs(f.at(0,2))<1e-15);
    CHECK(std::abs(f.at(1,2)-8*limit)<1e-15);
    CHECK(std::abs(f.at(0,1)-4*limit)<1e-15);
    advance_nonuniform(f,100,1,2,limit,g,bc);
    for (int p=0; p<9; ++p) CHECK(f.current()[p]>=-1e-15 && f.current()[p]<=1);

    // Fixing the smallest end removes its 32/s rate. Free x maximum is now 2/(.25*.75).
    const Mixed fixed{Dirichlet{17},NormalGradient{},NormalGradient{},NormalGradient{}};
    CHECK(std::abs(nonuniform_dt_limit(g,1,2,fixed)-3./56)<1e-16);
    const auto reject=[&](Mixed walls, double dt, int steps=1, double alpha=1, double k=2) {
        Field test(3,3);
        std::fill_n(test.exchange_data(),9,123.);
        std::fill_n(test.next(),9,-456.);
        must_throw<std::invalid_argument>([&]{ advance_nonuniform(test,steps,alpha,k,dt,g,walls); });
        for (int p=0; p<9; ++p) CHECK(test.current()[p]==123 && test.next()[p]==-456);
    };
    reject(bc,std::nextafter(limit,inf));
    reject(fixed,0.054);
    reject(fixed,0);
    reject(fixed,bad);
    reject(fixed,limit,-1);
    reject(fixed,limit,1,0);
    reject(fixed,limit,1,1,inf);
    reject(fixed,limit,1,1,-1);
    auto invalid=fixed;
    invalid.top=Dirichlet{18};
    reject(invalid,limit,0);
    invalid.top=Dirichlet{bad};
    reject(invalid,limit);
    invalid.top=Convection{-1,0};
    reject(invalid,limit);
    invalid.top=Convection{0,inf};
    reject(invalid,limit);
    invalid.top=NormalGradient{bad};
    reject(invalid,limit);
    Field wrong(3,4);
    must_throw<std::invalid_argument>([&]{ advance_nonuniform(wrong,1,1,2,limit,g,fixed); });
    CHECK(wrong.at(0,0)==0);
}

void extreme_difference()
{
    const RectilinearGrid g{Axis({0,0.5,1}),Axis({0,0.5,1})};
    const Mixed bc{Dirichlet{-1e308},NormalGradient{},NormalGradient{},NormalGradient{}};
    Field f(3,3);
    std::fill_n(f.exchange_data(),9,1e308);
    advance_nonuniform(f,1,1,1,0.01,g,bc);
    CHECK(std::abs(f.at(1,1)/1e308-0.92)<1e-15);
}

void steady()
{
    // T=4+3x. Both normal derivatives point out of the domain.
    const RectilinearGrid g{Axis({-1,-0.9,-0.6,0.2,1.5,2}),Axis({0,0.1,0.5,2})};
    const Mixed bc{NormalGradient{-3},Convection{2,16},NormalGradient{},NormalGradient{}};
    Field f(6,4);
    for (int p=0; p<24; ++p) f.exchange_data()[p]=4+3*g.x.node(p%6);
    const double dt=nonuniform_dt_limit(g,0.7,4,bc);
    advance_nonuniform(f,300,0.7,4,dt,g,bc);
    for (int p=0; p<24; ++p) CHECK(std::abs(f.current()[p]-4-3*g.x.node(p%6))<1e-12);
}
} // namespace

int main()
{
    std::cout << std::setprecision(17);
    geometry();
    uniform();
    stability();
    steady();
    extreme_difference();
    std::cout << "geometry, monotonicity, invalid-input isolation and linear equilibrium passed\n";
}
