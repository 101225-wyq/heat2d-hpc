#pragma once
#include "tile_partition.hpp"
#include <array>

namespace heat2d::detail {

// Block Jacobi on Cartesian products of 1..3 free columns and 1..3 free rows.
// Row-major local numbering keeps the LDL^T half-bandwidth at most three.
class VariableTilePreconditioner : public TilePartition {
    // Entry 0 is 1/D_i. Entries 1..3 are L(i,i-1), L(i,i-2), L(i,i-3).
    using Row=std::array<long double,4>;
    std::vector<Row> factors;

    static std::size_t span(const Starts& starts, std::size_t i, std::size_t n)
    {
        return (i+1<starts.size() ? starts[i+1] : n)-starts[i];
    }

    void factor(const ImplicitSystem& a, std::size_t base, std::size_t w, std::size_t h)
    {
        const auto size=w*h;
        std::array<Row,9> band{};
        for (std::size_t i=0; i<size; ++i) {
            const auto p=base+(i/w)*width+i%w;
            band[i][0]=a.diagonal[p]; // includes all off-block heat losses
            if (i%w) band[i][1]=edge(a,p,p-1);
            if (i>=w) band[i][w]=edge(a,p,p-width);
        }
        // Right-looking elimination. Update every in-band entry, including
        // fill between nodes without a face in the original stencil.
        for (std::size_t k=0; k<size; ++k) {
            Row row=band[k];
            row[0]=inverse(row[0]);
            factors.push_back(row);
            const auto end=std::min(k+w+1,size);
            for (std::size_t i=k+1; i<end; ++i) {
                const auto v=band[i][i-k];
                band[i][i-k]=v*row[0];
                for (std::size_t j=k+1; j<=i; ++j)
                    band[i][i-j]-=v*band[j][j-k];
            }
        }
    }

    template<std::size_t W, std::size_t H>
    void solve(const Row* f, const double* r, double* z) const
    {
        constexpr auto size=W*H;
        std::array<long double,size> v;
        for (std::size_t i=0; i<size; ++i) {
            v[i]=r[(i/W)*width+i%W];
            for (std::size_t d=1; d<=W && d<=i; ++d)
                v[i]-=f[i][d]*v[i-d];
        }
        for (std::size_t end=size; end>0; --end) {
            const auto i=end-1;
            v[i]*=f[i][0];
            for (std::size_t d=1; d<=W && i+d<size; ++d)
                v[i]-=f[i+d][d]*v[i+d];
            z[(i/W)*width+i%W]=checked(v[i]);
        }
    }

    template<std::size_t H>
    void strip(const Row*& f, const double* r, double* z) const
    {
        for (std::size_t i=0; i<xs.size(); ++i) {
            const auto x=xs[i], w=span(xs,i,width);
            switch (w) {
            case 1: solve<1,H>(f,r+x,z+x); break;
            case 2: solve<2,H>(f,r+x,z+x); break;
            case 3: solve<3,H>(f,r+x,z+x); break;
            default: throw std::logic_error("invalid tile width");
            }
            f+=w*H;
        }
    }

public:
    VariableTilePreconditioner(const ImplicitSystem& a, std::size_t cols,
                               const CutWeights* shared=nullptr)
        : TilePartition(a,cols,Mode::variable,shared)
    {
        factors.reserve(a.nodes.size());
        for (std::size_t j=0; j<ys.size(); ++j)
            for (std::size_t i=0; i<xs.size(); ++i)
                factor(a,ys[j]*width+xs[i],span(xs,i,width),span(ys,j,height));
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const
    {
        if (r.size()!=width*height || z.size()!=r.size())
            throw std::invalid_argument("invalid variable tile vector dimensions");
        const Row* f=factors.data();
        for (std::size_t j=0; j<ys.size(); ++j) {
            const auto p=ys[j]*width;
            switch (span(ys,j,height)) {
            case 1: strip<1>(f,r.data()+p,z.data()+p); break;
            case 2: strip<2>(f,r.data()+p,z.data()+p); break;
            case 3: strip<3>(f,r.data()+p,z.data()+p); break;
            default: throw std::logic_error("invalid tile height");
            }
        }
    }
};
} // namespace heat2d::detail
