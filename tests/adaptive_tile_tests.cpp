#include "check.hpp"
#include "../src/tile_preconditioner.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

namespace {
using namespace heat2d;
using Starts=std::vector<std::size_t>;

// Enumerate all legal masks, scoring each directly from undirected CSR
// edges. Prefer fewer interior singletons, then the larger mask.
Starts exhaustive(const detail::ImplicitSystem& a, std::size_t cols, bool vertical)
{
    auto coordinate=[&](std::size_t i) {
        const auto p=a.nodes[i]-a.nodes.front();
        return vertical ? p/cols : p%cols;
    };
    const auto edges=coordinate(a.nodes.size()-1);
    CHECK(edges<12);
    auto paired=[&](unsigned mask, std::size_t i) {
        return (mask & (1u<<(edges-1-i)))!=0;
    };
    unsigned best=0, isolated=0;
    long double maximum=-1;
    for (unsigned mask=0; mask<(1u<<edges); ++mask) {
        if (mask & (mask>>1)) continue;
        long double score=0;
        for (std::size_t i=0; i<a.nodes.size(); ++i)
            for (auto t=a.offsets[i]; t<a.offsets[i+1]; ++t) {
                const auto j=a.columns[t];
                if (j>i && coordinate(j)>coordinate(i) && paired(mask,coordinate(i)))
                    score-=a.values[t];
            }
        unsigned singles=0;
        for (std::size_t i=1; i<edges; ++i)
            if (!paired(mask,i-1) && !paired(mask,i)) ++singles;
        if (score>maximum || (score==maximum && singles<=isolated)) {
            best=mask;
            isolated=singles;
            maximum=score;
        }
    }
    Starts starts{0};
    for (std::size_t i=0; i<edges; ++i)
        if (!paired(best,i)) starts.push_back(i+1);
    return starts;
}

void verify(const Axis& x, const Axis& y, const Mixed& bc,
            const Starts& expected_x, const Starts& expected_y, MaterialMap m={})
{
    const auto cols=static_cast<std::size_t>(x.size());
    if (m.empty()) m.assign(cols*y.size(),{1,1,0});
    const auto a=detail::assemble_implicit({x,y},m,bc,.125);
    const auto xs=exhaustive(a,cols,false), ys=exhaustive(a,cols,true);
    CHECK(xs==expected_x && ys==expected_y);
    const detail::TilePreconditioner tile(a,cols,true);
    CHECK(tile.x_starts()==xs && tile.y_starts()==ys);

    // Form the independently chosen principal blocks. Applying every
    // basis vector checks all columns, including singleton edge blocks.
    const auto n=a.nodes.size();
    std::vector<double> r(n), z(n);
    auto group=[&](std::size_t i) {
        const auto p=a.nodes[i]-a.nodes.front();
        return std::make_pair(std::upper_bound(xs.begin(),xs.end(),p%cols),
                              std::upper_bound(ys.begin(),ys.end(),p/cols));
    };
    for (std::size_t col=0; col<n; ++col) {
        r[col]=1;
        std::fill(z.begin(),z.end(),std::numeric_limits<double>::quiet_NaN());
        tile.apply(r,z);
        for (std::size_t i=0; i<n; ++i) {
            CHECK(std::isfinite(z[i]));
            if (group(i)!=group(col)) CHECK(z[i]==0.);
            long double defect=-r[i], scale=r[i];
            for (auto t=a.offsets[i]; t<a.offsets[i+1]; ++t) {
                const auto j=a.columns[t];
                if (group(i)!=group(j)) continue;
                const long double v=static_cast<long double>(a.values[t])*z[j];
                defect+=v;
                scale+=std::abs(v);
            }
            CHECK(std::abs(defect)<=128*std::numeric_limits<double>::epsilon()*scale);
        }
        r[col]=0;
    }
}
} // namespace

int main()
{
    const Axis three({0,1,2}), five({0,1,2,3,4});
    // Uniform ties and an exact tie between one central and two outer edges.
    verify(five,Axis({0,1,1.5,2.5}),{},{0,2,4},{0,2});
    // Edge 3 is mandatory. Equal strength elsewhere should leave node 0
    // single rather than introducing an isolated interior row or column.
    verify(Axis({0,1,2,3,3.125}),Axis({0,.125,1.125,2.125,3.125}),
           {},{0,1,3},{0,2,4});
    // The strongest edge loses to its two neighbours on x but wins on y.
    verify(Axis({0,1,1.75,2.75}),Axis({0,1,1.125,2.125}),{},{0,2},{0,1,3});
    // Opposite parities on one axis require a change of pairing phase.
    verify(Axis({0,.125,1.125,2.125,2.25}),Axis({0,1,1.125,2.125,3.125,3.25}),
           {},{0,2,3},{0,1,3,4});

    // One local peak on x=0..1 exceeds any individual face on x=1..2.
    // The summed conductances nevertheless favour the central edge.
    MaterialMap m;
    for (double k : {2200.,2200.,1.,1., 1.,10.,10.,1., 1.,10.,10.,1., 1.,10.,10.,1.})
        m.push_back({k,1.,0.});
    verify(Axis({0,1,2,3}),Axis({0,.01,1,2}),{},{0,1,3},{0,2},m);

    const Dirichlet d{30};
    const Convection c{4,18};
    const NormalGradient n{2};
    // Low Dirichlet walls exclude the shortest gaps from the free graph.
    const Axis cut({0,.015625,1.015625,1.140625,2.140625});
    verify(cut,cut,{d,n,d,c},{0,1,3},{0,1,3});
    verify(three,five,{d,d,c,n},{0},{0,2,4});
    verify(five,three,{n,c,d,d},{0,2,4},{0});
    verify(three,three,{d,d,d,d},{0},{0});
    std::cout << "Adaptive tiles: exhaustive matching and principal inverse passed\n";
}
