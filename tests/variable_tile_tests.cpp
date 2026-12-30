#include "check.hpp"
#include "../src/variable_tile_preconditioner.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

namespace {
using namespace heat2d;
using Starts=std::vector<std::size_t>;
constexpr auto eps=std::numeric_limits<double>::epsilon();

// Exhaust every subset of retained cuts. Three consecutive retained edges
// would join four vertices. Score directly from the free CSR upper triangle.
Starts exhaustive(const detail::ImplicitSystem& a, std::size_t cols, bool vertical)
{
    auto coord=[&](std::size_t i) {
        auto p=a.nodes[i]-a.nodes.front();
        return vertical ? p/cols : p%cols;
    };
    const auto edges=coord(a.nodes.size()-1);
    CHECK(edges<12);
    unsigned best=0, singles=0;
    long double maximum=-1;
    auto kept=[&](unsigned mask, std::size_t i) {
        return (mask & (1u<<(edges-i-1)))!=0;
    };
    for (unsigned mask=0; mask<(1u<<edges); ++mask) {
        if (mask & (mask>>1) & (mask>>2)) continue;
        long double weight=0;
        for (std::size_t i=0; i<a.nodes.size(); ++i)
            for (auto k=a.offsets[i]; k<a.offsets[i+1]; ++k) {
                const auto j=a.columns[k];
                if (j>i && coord(j)>coord(i) && kept(mask,coord(i))) weight-=a.values[k];
            }
        unsigned isolated=0;
        for (std::size_t i=0; i<=edges; ++i)
            if ((!i || !kept(mask,i-1)) && (i==edges || !kept(mask,i))) ++isolated;
        // The most significant bit is the first cut, so a larger mask
        // takes a longer block at the first differing position.
        const auto tolerance=32*eps*std::max(maximum,weight);
        if (weight>maximum+tolerance ||
            (std::abs(maximum-weight)<=tolerance && isolated<=singles)) {
            best=mask;
            maximum=weight;
            singles=isolated;
        }
    }
    Starts starts{0};
    for (std::size_t i=0; i<edges; ++i)
        if (!kept(best,i)) starts.push_back(i+1);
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
    const detail::VariableTilePreconditioner tiles(a,cols);
    CHECK(tiles.x_starts()==xs && tiles.y_starts()==ys);

    // Reconstruct B from the expected groups, preserving full A_ii even
    // at fixed walls and block interfaces. Check B*apply(I) columnwise.
    auto group=[&](std::size_t i) {
        const auto p=a.nodes[i]-a.nodes.front();
        return std::make_pair(std::upper_bound(xs.begin(),xs.end(),p%cols),
                              std::upper_bound(ys.begin(),ys.end(),p/cols));
    };
    const auto n=a.nodes.size();
    std::vector<double> r(n), z(n);
    for (std::size_t col=0; col<n; ++col) {
        r[col]=1;
        std::fill(z.begin(),z.end(),std::numeric_limits<double>::quiet_NaN());
        tiles.apply(r,z);
        for (std::size_t i=0; i<n; ++i) {
            CHECK(std::isfinite(z[i]));
            if (group(i)!=group(col)) CHECK(z[i]==0);
            long double defect=-r[i], scale=r[i];
            for (auto k=a.offsets[i]; k<a.offsets[i+1]; ++k) {
                const auto j=a.columns[k];
                if (group(i)!=group(j)) continue;
                const auto v=static_cast<long double>(a.values[k])*z[j];
                defect+=v;
                scale+=std::abs(v);
            }
            CHECK(std::abs(defect)<=256*eps*scale);
        }
        r[col]=0;
    }
}
} // namespace

int main()
{
    const Dirichlet d{30};
    const Convection c{4,18};
    const NormalGradient n{2};
    const Axis three({0,1,2}), four({0,1,2,3});
    // Simultaneous 1+3+2 and 2+3+1 groups exercise all nine tile shapes.
    // Elimination removes the shortest wall gaps and shifts both origins.
    verify(Axis({0,.015625,1,1.03125,1.0625,2,3}),
           Axis({0,.015625,1,2,2.03125,2.0625,3}),{d,n,d,c},{0,1,4},{0,2,5});
    // Uniform cuts. Avoid 3+1 on four nodes, choose 3+2 over 2+3 on five.
    verify(four,Axis({0,1,2,3,4}),{},{0,2},{0,3});
    verify(Axis({0,1,2,3,4,5,6}),three,{},{0,3,5},{0});
    // A slightly stronger middle link falls inside (x) or outside (y)
    // the tie threshold. On y the two winning triplets have equal weight.
    verify(Axis({0,1,2-0x1p-48,3-0x1p-48}),Axis({0,1,2-0x1p-40,3-0x1p-40}),
           {},{0,2},{0,3});
    // Equal spacing, but conductivity favours a leading x triplet and
    // a trailing y triplet. Variable capacity changes the block inverses.
    MaterialMap m;
    for (double ky : {1.,4.,4.,4.})
        for (double kx : {4.,4.,4.,1.}) m.push_back({kx*ky,1.+kx+ky,0});
    verify(four,four,{n,c,c,n},{0,3},{0,1},m);
    verify(three,four,{d,d,d,n},{0},{0});
    verify(four,three,{d,n,d,d},{0},{0});
    verify(three,three,{d,d,d,d},{0},{0});
    std::cout << "Variable tile enumeration and all nine principal inverse shapes passed\n";
}
