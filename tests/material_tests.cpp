#include "check.hpp"
#include "heat2d/material.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

namespace {
using namespace heat2d;
const RectilinearGrid unit{Axis({0,1,2}),Axis({0,1,2})};

void hand_checks()
{
    Field f(3,3);
    MaterialMap map(9,{1,1,0});
    CHECK(material_dt_limit(unit,map,{})==0.25);
    // The right half gap has k=3. At the centre, q/C=2 and
    // the rate to the right is (1/(1/2+1/6))/2 = 3/4.
    map[4]={1,2,4};
    map[5]={3,6,0};
    f.exchange_data()[5]=8;
    advance_material(f,1,.125,unit,map,{});
    CHECK(f.at(1,1)==1 && f.next()[4]==0);
    CHECK(f.at(2,1)==7 && f.next()[5]==8);

    // At the bottom left two half-widths contribute 2*k*g/C
    // and 2*h*(ambient-T)/C. The volume source enters only once.
    map.assign(9,{2,4,-8});
    const Mixed walls{NormalGradient{3},NormalGradient{},Convection{4,10},NormalGradient{}};
    CHECK(material_dt_limit(unit,map,walls)==.25);
    Field corner(3,3);
    advance_material(corner,1,.125,unit,map,walls);
    CHECK(corner.at(0,0)==.125*(3+20-2));
    CHECK(corner.at(1,1)==-.25);
    // Changing only the volume source leaves the monotonicity limit unchanged.
    for (auto& m : map) m.source=1234;
    CHECK(material_dt_limit(unit,map,walls)==.25);
}

void constant_limit()
{
    const RectilinearGrid g{Axis::stretched(8,1.25,.6),Axis::stretched(6,.75,-.3)};
    const MaterialMap m(63,{2,4,0});
    double worst=0;
    int pairs=0;
    auto side=[](int type, int i)->Boundary {
        if (type%3==0) return Dirichlet{21};
        if (type%3==1) return NormalGradient{i-1.5};
        return Convection{2.*i,5.*i};
    };
    for (int code=0; code<81; ++code) {
        const Mixed bc{side(code,1),side(code/3,2),side(code/9,3),side(code/27,4)};
        Field a(9,7);
        for (int p=0; p<63; ++p) {
            a.exchange_data()[p]=15+p%17;
            a.next()[p]=p-43;
        }
        Field b=a;
        const double limit=nonuniform_dt_limit(g,.5,2,bc), other=material_dt_limit(g,m,bc);
        CHECK(std::abs(limit-other)<=1e-14*limit);
        const double dt=.8*std::min(limit,other);
        for (int n : {0,1,2,17}) {
            advance_nonuniform(a,n,.5,2,dt,g,bc);
            advance_material(b,n,dt,g,m,bc);
            for (int p=0; p<63; ++p) {
                for (double diff : {a.current()[p]-b.current()[p],a.next()[p]-b.next()[p]}) {
                    CHECK(std::abs(diff)<=1e-12);
                    worst=std::max(worst,std::abs(diff));
                }
            }
            ++pairs;
        }
    }
    std::cout << "constant material: " << pairs << " buffer pairs, max error " << worst << '\n';
}

void errors()
{
    const double inf=std::numeric_limits<double>::infinity();
    Field f(3,3);
    std::fill_n(f.exchange_data(),9,19.);
    std::fill_n(f.next(),9,-1.);
    const MaterialMap map(9,{1,1,0});
    const Mixed wall{Dirichlet{40},NormalGradient{},NormalGradient{},NormalGradient{}};
    const double dt=material_dt_limit(unit,map,wall);
    const auto reject=[&](const MaterialMap& m, const Mixed& bc, int steps, double step) {
        must_throw<std::invalid_argument>([&]{advance_material(f,steps,step,unit,m,bc);});
        for (int i=0; i<9; ++i) CHECK(f.current()[i]==19 && f.next()[i]==-1);
    };
    reject({},wall,0,dt);
    for (Material bad : {Material{0,1,0},{1,-1,0},{1,1,NAN},{inf,1,0},{1,inf,0}}) {
        auto copy=map;
        copy.back()=bad;
        reject(copy,wall,1,dt);
    }
    reject(map,wall,-1,dt);
    for (double h : {0.,-dt,inf,std::nextafter(dt,inf)}) reject(map,wall,1,h);
    Mixed bad=wall;
    bad.bottom=Dirichlet{0};
    reject(map,bad,1,dt);
    bad.bottom=Convection{-1,10};
    reject(map,bad,1,dt);
    bad.bottom=NormalGradient{inf};
    reject(map,bad,1,dt);
    Field wrong(4,3);
    must_throw<std::invalid_argument>([&]{advance_material(wrong,1,dt,unit,map,{});});
    advance_material(f,1,dt,unit,map,wall);
    CHECK(f.at(0,0)==40 && f.next()[0]==40);
    const double max=std::numeric_limits<double>::max();
    std::fill_n(f.exchange_data(),9,max);
    auto heating=map;
    heating.back().source=max;
    must_throw<std::overflow_error>([&]{advance_material(f,2,.25,unit,heating,{});});
    for (int i=0; i<9; ++i) CHECK(f.current()[i]==max);
    // A neighbour difference can overflow double even for a bounded answer.
    f.exchange_data()[4]=-max;
    advance_material(f,1,.125,unit,map,{});
    CHECK(f.at(1,1)==0);
}
} // namespace

int main()
{
    hand_checks();
    constant_limit();
    errors();
}
