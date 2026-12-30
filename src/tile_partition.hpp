#pragma once
#include "preconditioner_selection.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace heat2d::detail {

// All block sizes use the same free-node indexing and physical face weights.
class TilePartition {
protected:
    enum class Mode { fixed, adaptive, variable };
    std::size_t width=1, height=0;
    using Starts=std::vector<std::size_t>;
    Starts xs, ys;

    // Suffix DP over all contiguous segments of one to three nodes.
    // Only the edges internal to the first segment contribute to its score.
    static Starts segments(const std::vector<long double>& weight)
    {
        const auto n=weight.size()+1;
        struct Score { long double total=0; std::size_t singles=0; };
        std::vector<Score> best(n+1);
        std::vector<unsigned char> length(n,1);
        constexpr long double eps=32*std::numeric_limits<double>::epsilon();
        for (std::size_t end=n; end>0; --end) {
            const auto i=end-1;
            best[i]={best[end].total,best[end].singles+1};
            long double internal=0;
            for (std::size_t k=2; k<=3 && k<=n-i; ++k) {
                internal+=weight[i+k-2];
                const auto total=internal+best[i+k].total;
                const auto delta=total-best[i].total;
                const auto tie=eps*std::max(total,best[i].total);
                // Equal scores favour fewer singletons, then the longer first segment.
                if (delta>tie || (std::abs(delta)<=tie && best[i+k].singles<=best[i].singles)) {
                    best[i]={total,best[i+k].singles};
                    length[i]=static_cast<unsigned char>(k);
                }
            }
        }
        Starts starts;
        for (std::size_t i=0; i<n; i+=length[i]) starts.push_back(i);
        return starts;
    }

    // Weighted matching on a path. At i, leave i alone or take its
    // outgoing edge and skip its other endpoint. Spacing roundoff should
    // not move an equally good singleton from an endpoint into the interior.
    static Starts pairing(const std::vector<long double>& weight)
    {
        struct Score { long double total=0; std::size_t interior=0; };
        const auto n=weight.size()+1;
        std::vector<Score> best(n+1);
        std::vector<unsigned char> length(n,1);
        constexpr long double eps=32*std::numeric_limits<double>::epsilon();
        for (std::size_t j=n-1; j>0; --j) {
            const auto i=j-1;
            auto skip=best[j];
            if (i!=0) ++skip.interior;
            auto take=best[j+1];
            take.total+=weight[i];
            const auto delta=take.total-skip.total;
            const auto tie=eps*std::max(take.total,skip.total);
            if (delta>tie || (std::abs(delta)<=tie && take.interior<=skip.interior)) {
                best[i]=take;
                length[i]=2;
            } else {
                best[i]=skip;
            }
        }
        Starts starts;
        for (std::size_t i=0; i<n; i+=length[i]) starts.push_back(i);
        return starts;
    }

    void partition(const ImplicitSystem& a, std::size_t cols, Mode mode, const CutWeights* shared)
    {
        if (mode==Mode::fixed) {
            for (std::size_t x=0; x<width; x+=2) xs.push_back(x);
            for (std::size_t y=0; y<height; y+=2) ys.push_back(y);
            return;
        }
        auto select=[&](const CutWeights& weights) {
            const auto choose=mode==Mode::variable ? segments : pairing;
            xs=choose(weights.x);
            ys=choose(weights.y);
        };
        if (shared) select(*shared);
        else select(CutWeights(a,cols));
    }

    static bool paired(const Starts& starts, std::size_t i, std::size_t n)
    {
        return (i+1<starts.size() ? starts[i+1] : n)-starts[i]==2;
    }

    static long double inverse(long double pivot)
    {
        if (!(pivot>0 && std::isfinite(pivot) && std::isfinite(1.L/pivot)))
            throw std::runtime_error("invalid tile LDL pivot");
        return 1.L/pivot;
    }

    static double checked(long double value)
    {
        if (!(std::abs(value)<=std::numeric_limits<double>::max()))
            throw std::overflow_error("tile solve overflow");
        const double result=static_cast<double>(value);
        if (value!=0 && result==0) throw std::overflow_error("tile solve underflow");
        return result;
    }

    static long double edge(const ImplicitSystem& a, std::size_t i, std::size_t j)
    {
        auto entry=[&](std::size_t row, std::size_t col) {
            for (auto k=a.offsets[row]; k<a.offsets[row+1]; ++k)
                if (a.columns[k]==col) return a.values[k];
            throw std::logic_error("missing tile CSR edge");
        };
        const double v=entry(i,j);
        if (!(v<0 && v==entry(j,i))) throw std::logic_error("invalid tile CSR edge");
        return v;
    }

    TilePartition(const ImplicitSystem& a, std::size_t cols, Mode mode, const CutWeights* shared)
    {
        const auto n=a.nodes.size();
        if (!cols || !n || a.diagonal.size()!=n || a.offsets.size()!=n+1 ||
            a.offsets.front()!=0 || a.offsets.back()!=a.columns.size() ||
            a.columns.size()!=a.values.size())
            throw std::invalid_argument("invalid tile system dimensions");
        while (width<n && a.nodes[width]/cols==a.nodes.front()/cols) ++width;
        if (n%width) throw std::logic_error("nonrectangular free grid");
        height=n/width;
        for (std::size_t i=0; i<n; ++i) {
            if (a.nodes[i]!=a.nodes.front()+(i/width)*cols+i%width ||
                a.offsets[i]>=a.offsets[i+1])
                throw std::logic_error("invalid free grid or CSR offsets");
        }
        if (shared && (shared->x.size()!=width-1 || shared->y.size()!=height-1))
            throw std::logic_error("inconsistent cut weights");
        partition(a,cols,mode,shared);
    }

public:
    const Starts& x_starts() const { return xs; }
    const Starts& y_starts() const { return ys; }

};
} // namespace heat2d::detail
