#pragma once
#include "tile_partition.hpp"

namespace heat2d::detail {

// Cartesian product of disjoint pairs and singletons on the two free axes.
// Local order is (p, p+1, p+width, p+width+1). The five-point stencil
// has no 3-0 edge. Eliminating 0 introduces the essential 2-1 fill.
class TilePreconditioner : public TilePartition {
    struct Factor {
        long double inv0, inv1, inv2, inv3;
        long double l10, l20, l21, l31, l32;
    };
    std::vector<Factor> blocks;

    Factor factor(const ImplicitSystem& a, std::size_t p, bool right, bool up) const
    {
        // Pad absent nodes at odd edges with decoupled unit pivots. Keep
        // the entire physical diagonal, including losses across tile edges.
        const auto q=p+width;
        const auto& d=a.diagonal;
        const long double a10=right ? edge(a,p+1,p) : 0;
        const long double a20=up ? edge(a,q,p) : 0;
        const long double a31=right && up ? edge(a,q+1,p+1) : 0;
        const long double a32=right && up ? edge(a,q+1,q) : 0;
        Factor f;
        f.inv0=inverse(d[p]);
        f.l10=a10*f.inv0;
        f.l20=a20*f.inv0;
        f.inv1=inverse((right ? d[p+1] : 1)-f.l10*a10);
        const long double s21=-f.l20*a10;
        f.l21=s21*f.inv1;
        f.l31=a31*f.inv1;
        f.inv2=inverse((up ? d[q] : 1)-f.l20*a20-f.l21*s21);
        const long double s32=a32-f.l31*s21;
        f.l32=s32*f.inv2;
        f.inv3=inverse((right && up ? d[q+1] : 1)-f.l31*a31-f.l32*s32);
        return f;
    }

public:
    TilePreconditioner(const ImplicitSystem& a, std::size_t cols, bool adaptive=false,
                       const CutWeights* shared=nullptr)
        : TilePartition(a,cols,adaptive ? Mode::adaptive : Mode::fixed,shared)
    {
        blocks.reserve(xs.size()*ys.size());
        for (std::size_t j=0; j<ys.size(); ++j)
            for (std::size_t i=0; i<xs.size(); ++i)
                blocks.push_back(factor(a,ys[j]*width+xs[i],paired(xs,i,width),paired(ys,j,height)));
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const
    {
        if (r.size()!=width*height || z.size()!=r.size())
            throw std::invalid_argument("invalid tile vector dimensions");
        std::size_t k=0;
        for (std::size_t j=0; j<ys.size(); ++j) {
            const bool up=paired(ys,j,height);
            for (std::size_t i=0; i<xs.size(); ++i) {
                const bool right=paired(xs,i,width);
                const auto p=ys[j]*width+xs[i], q=p+width;
                const auto& f=blocks[k++];
                const long double v0=r[p];
                const long double v1=(right ? r[p+1] : 0)-f.l10*v0;
                const long double v2=(up ? r[q] : 0)-f.l20*v0-f.l21*v1;
                const long double v3=(right && up ? r[q+1] : 0)-f.l31*v1-f.l32*v2;
                const long double z3=v3*f.inv3;
                const long double z2=v2*f.inv2-f.l32*z3;
                const long double z1=v1*f.inv1-f.l21*z2-f.l31*z3;
                z[p]=checked(v0*f.inv0-f.l10*z1-f.l20*z2);
                if (right) z[p+1]=checked(z1);
                if (up) z[q]=checked(z2);
                if (right && up) z[q+1]=checked(z3);
            }
        }
    }
};
} // namespace heat2d::detail
