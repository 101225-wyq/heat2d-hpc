#include "../src/material_step.hpp"
#include "check.hpp"
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <vector>

using namespace heat2d;

int main()
{
    constexpr int rows=5;
    constexpr double top=std::numeric_limits<double>::max();
    const Boundary options[]={Dirichlet{30},NormalGradient{-.12},Convection{4,17},
                              Convection{0,top},NormalGradient{0}};
    int tested=0, walls=0, overflow=0;
    // Reuse each row object through multiple shapes and boundary kinds.
    detail::MaterialRow scalar, packed;
    for (int n : {3,4,5,9,16,31,64,257}) {
        const RectilinearGrid g{Axis::stretched(n-1,1.4,.64),Axis::stretched(rows-1,.9,-.39)};
        std::vector<double> initial(rows*n), f(n), s(n);
        MaterialMap map(rows*n);
        for (int mode=0; mode<5; ++mode) {
            for (int p=0; p<rows*n; ++p) {
                const double cases[]={15+std::sin(p*.2)*45,p%2 ? top : -top,top,-top,0.};
                initial[p]=cases[mode];
                map[p]={p%3 ? 1. : 7.,.8+p%9,mode==2 ? top*.75 : mode==4 ? 0. : p%17-5.};
            }
            for (int id=0; id<625; ++id) {
                const Mixed bc{options[id%5],options[(id/5)%5],options[(id/25)%5],options[id/125]};
                const double dt=.9*material_dt_limit(g,map,bc);
                auto a=initial, b=initial;
                for (int j=0; j<rows; ++j) {
                    const int offset=j*n;
                    const auto* m=map.data()+offset;
                    const double x=scalar.prepare(g,bc,j,m,dt,true,false);
                    const double y=packed.prepare(g,bc,j,m,dt,true,true);
                    CHECK(x==y);
                    // Row-level differential test, including arbitrary neighbours
                    // before wall projection. Full-slab tests project all rows.
                    scalar.project(a.data()+offset);
                    packed.project(b.data()+offset);
                    CHECK(std::memcmp(a.data()+offset,b.data()+offset,n*sizeof(double))==0);
                    const bool ok=scalar.update(a.data()+offset,f.data());
                    CHECK(ok==packed.update(b.data()+offset,s.data()));
                    CHECK(std::memcmp(f.data(),s.data(),n*sizeof(double))==0);
                    ++tested;
                    if (j==0 || j==rows-1) ++walls;
                    if (!ok) ++overflow;
                }
            }
        }
    }
    CHECK(tested==125000 && walls==50000 && overflow>0);
    std::cout << "rows=" << tested << " walls=" << walls << " overflow=" << overflow << '\n';
}
