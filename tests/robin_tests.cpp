#include "heat2d/robin.hpp"
#include "heat2d/neumann.hpp"
#include "check.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace {
using namespace heat2d;
constexpr double alpha = 0.5, k = 2, dx = 0.5, dy = 0.25;
constexpr double tol = 1e-12;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double bad_nan = std::numeric_limits<double>::quiet_NaN();

void corner_limits()
{
    // Move the two strongest faces around all four corners. At the limit
    // the old corner weight is zero. Only the two ambient terms remain
    // for this isolated pulse, giving (8*2 + 4*(-1))/32.
    constexpr double limit = 1.0/32; // inverse dt = 4 + 16 + 8 + 4
    for (int corner = 0; corner < 4; ++corner) {
        Robin bc{{8,2}, {1,1}, {2,-1}, {0.5,0}};
        if (corner & 1) std::swap(bc.left,bc.right);
        if (corner & 2) std::swap(bc.bottom,bc.top);
        CHECK(robin_dt_limit(alpha,k,dx,dy,bc) == limit);
        Field f(7,4);
        const int i = (corner & 1) ? 6 : 0, j = (corner & 2) ? 3 : 0;
        const int pos = j*f.cols()+i;
        f.exchange_data()[pos] = 3;
        std::fill_n(f.next(),f.cols()*f.rows(),-9.0);
        must_throw<std::invalid_argument>([&] {
            advance_robin(f,1,alpha,k,std::nextafter(limit,inf),dx,dy,bc);
        });
        for (int p=0; p<f.cols()*f.rows(); ++p) {
            CHECK(f.current()[p] == (p==pos ? 3 : 0));
            CHECK(f.next()[p] == -9);
        }
        for (int t=0; t<40; ++t) {
            advance_robin(f,1,alpha,k,limit,dx,dy,bc);
            if (t==0) {
                CHECK(f.at(i,j) == 0.375);
                CHECK(f.next()[pos] == 3);
            }
            for (int p=0; p<f.cols()*f.rows(); ++p)
                CHECK(f.current()[p] >= -1-tol && f.current()[p] <= 3+tol);
        }
    }
}

void steady_slab()
{
    // L=2, flux (44-30)/(1/2 + L/k + 1/4) = 8, T(x)=40-4x.
    const Robin bc{{2,44},{4,30},{0,-5},{0,90}};
    Field initial(5,8);
    for (int j=0; j<initial.rows(); ++j)
        for (int i=0; i<initial.cols(); ++i)
            initial.exchange_data()[j*initial.cols()+i] = 40-4*i*dx;
    for (int steps : {0,1,2,17}) {
        Field f = initial;
        advance_robin(f,steps,alpha,k,1.0/64,dx,dy,bc);
        for (int p=0; p<f.cols()*f.rows(); ++p) {
            CHECK(std::abs(f.current()[p]-initial.current()[p]) < tol);
            CHECK(std::abs(f.next()[p]-(steps ? initial.current()[p] : 0)) < tol);
        }
    }
}

void insulated()
{
    const Robin bc{{0,1},{0,-7},{0,10},{0,50}};
    CHECK(std::abs(robin_dt_limit(alpha,k,dx,dy,bc)-1.0/20) < tol);
    Field f(5,6);
    f.exchange_data()[0] = -1;
    f.set_inside(2,3,3);
    Field ref = f;
    advance_robin(f,13,alpha,k,1.0/32,dx,dy,bc);
    advance_neumann(ref,13,alpha,1.0/32,dx,dy);
    for (int p=0; p<f.cols()*f.rows(); ++p) {
        CHECK(std::abs(f.current()[p]-ref.current()[p]) < tol);
        CHECK(std::abs(f.next()[p]-ref.next()[p]) < tol);
    }
}

void strong_cooling()
{
    // A valid small dt must not overflow an intermediate Bi * temperature.
    const Robin bc{{1e307,0},{},{},{}};
    Field f(3,3);
    std::fill_n(f.exchange_data(),9,100.0);
    advance_robin(f,1,1,1,2.5e-308,1,1,bc);
    CHECK(std::abs(f.at(0,1)-50)<tol);
    CHECK(f.at(1,1)==100);
}

void invalid_inputs()
{
    Field f(3,3);
    const auto reject = [&](double a, double conductivity, double x, double y, Robin bc) {
        must_throw<std::invalid_argument>([&] { robin_dt_limit(a,conductivity,x,y,bc); });
        must_throw<std::invalid_argument>([&] {
            advance_robin(f,1,a,conductivity,0.125,x,y,bc);
        });
    };
    must_throw<std::invalid_argument>([&] { advance_robin(f,-1,1,1,0.125,1,1,{}); });
    for (double v : {0.,-1.,inf,-inf,bad_nan}) {
        reject(v,1,1,1,{});
        reject(1,v,1,1,{});
        reject(1,1,v,1,{});
        reject(1,1,1,v,{});
        must_throw<std::invalid_argument>([&] { advance_robin(f,1,1,1,v,1,1,{}); });
        for (auto side : {&Robin::left,&Robin::right,&Robin::bottom,&Robin::top}) {
            Robin bc{};
            if (v!=0) {
                bc.*side = {v,1};
                reject(1,1,1,1,bc);
            }
            if (!std::isfinite(v)) {
                bc.*side = {1,v};
                reject(1,1,1,1,bc);
            }
        }
    }
}
}

int main()
{
    corner_limits();
    steady_slab();
    insulated();
    strong_cooling();
    invalid_inputs();
}
