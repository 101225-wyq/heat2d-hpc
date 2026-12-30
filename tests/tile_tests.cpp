#include "check.hpp"
#include "../src/tile_preconditioner.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

namespace {
using namespace heat2d;
using detail::TilePreconditioner;

void check_tiles(int nx, int ny, const Mixed& bc)
{
    const RectilinearGrid g{Axis::stretched(nx-1,1.,.995),Axis::stretched(ny-1,2.,.99)};
    MaterialMap materials;
    for (int i=0; i<nx*ny; ++i)
        materials.push_back({i%3 ? 2. : 123.,.5+i,-3.});
    const auto a=detail::assemble_implicit(g,materials,bc,.05);
    const auto n=a.nodes.size();
    const TilePreconditioner solve(a,nx);
    std::vector<double> r(n), z(n);
    std::vector<long double> inverse(n*n);

    // Independently select principal blocks by original physical coordinates.
    auto tile=[&](std::size_t i) {
        const auto p=a.nodes[i]-a.nodes.front();
        return std::make_pair(p%nx/2,p/nx/2);
    };
    // Verify every column of B * solve(I) against the identity. Scale
    // cancellation on strongly stretched grids by |B| * |z| + |r|.
    constexpr double tol=128*std::numeric_limits<double>::epsilon();
    for (std::size_t j=0; j<n; ++j) {
        r[j]=1;
        std::fill(z.begin(),z.end(),std::numeric_limits<double>::quiet_NaN());
        solve.apply(r,z);
        for (std::size_t i=0; i<n; ++i) {
            CHECK(std::isfinite(z[i]));
            if (tile(i)!=tile(j)) CHECK(z[i]==0.);
            inverse[i*n+j]=z[i];
            long double residual=-r[i], scale=r[i];
            for (auto t=a.offsets[i]; t<a.offsets[i+1]; ++t) {
                const auto c=a.columns[t];
                if (tile(i)!=tile(c)) continue;
                const long double term=static_cast<long double>(a.values[t])*z[c];
                residual+=term;
                scale+=std::abs(term);
            }
            CHECK(std::abs(residual)<=tol*scale);
        }
        r[j]=0;
    }
    // Check symmetry and positive definiteness of the actual inverse by
    // independent dense Cholesky, overwriting only the lower triangle.
    for (std::size_t i=0; i<n; ++i) {
        for (std::size_t j=0; j<=i; ++j) {
            long double entry=inverse[i*n+j];
            CHECK(std::abs(entry-inverse[j*n+i])<=tol*std::abs(entry));
            for (std::size_t k=0; k<j; ++k) entry-=inverse[i*n+k]*inverse[j*n+k];
            if (i==j) CHECK(entry>0);
            inverse[i*n+j]=i==j ? std::sqrt(entry) : entry/inverse[j*n+j];
        }
    }
}

void guards()
{
    const RectilinearGrid g{Axis({0,1,2}),Axis({0,1,2})};
    auto a=detail::assemble_implicit(g,MaterialMap(9,{1,1,0}),{},.125);
    must_throw<std::invalid_argument>([&]{ TilePreconditioner bad(a,0); });
    std::vector<double> r(9), z(9);
    const TilePreconditioner solve(a,3);
    r[0]=std::numeric_limits<double>::max();
    must_throw<std::overflow_error>([&]{ solve.apply(r,z); });
    z.pop_back();
    must_throw<std::invalid_argument>([&]{ solve.apply(r,z); });
    auto broken=a;
    broken.nodes.back()+=1;
    must_throw<std::logic_error>([&]{ TilePreconditioner bad(broken,3); });
    broken=a;
    broken.values[1]*=.5;
    must_throw<std::logic_error>([&]{ TilePreconditioner bad(broken,3); });
    // A positive diagonal alone does not ensure positive Schur pivots.
    a.diagonal[0]=a.values[0]=1e-10;
    must_throw<std::runtime_error>([&]{ TilePreconditioner bad(a,3); });
}
} // namespace

int main()
{
    const heat2d::Dirichlet d{30};
    const heat2d::NormalGradient n{2};
    const heat2d::Convection c{4,18};
    check_tiles(6,4,{});
    check_tiles(7,5,{n,c,c,n});
    check_tiles(6,5,{d,n,d,c});
    check_tiles(5,6,{c,d,n,d});
    check_tiles(3,7,{d,d,n,c});
    check_tiles(7,3,{n,c,d,d});
    check_tiles(3,3,{d,d,d,d});
    guards();
    std::cout << "Tile inverse, SPD, odd edges, prescribed sides and failure guards passed\n";
}
