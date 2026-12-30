#pragma once
#include "heat2d/material.hpp"
#include <algorithm>
#include <charconv>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace accuracy {
// Gap numbers refer to the lower node. Use an exact geometric reflection
// for the last layout so the field and grid can be compared after rotation.
inline heat2d::Axis layout_axis(int n, int ratio, std::string_view name, bool y)
{
    if (n<8 || n==std::numeric_limits<int>::max() || ratio<1)
        throw std::invalid_argument("expected at least 8 intervals and a positive ratio");
    if (name=="uniform") {
        if (ratio!=1) throw std::invalid_argument("uniform requires unit ratio");
        return heat2d::Axis::stretched(n,1,0);
    }
    std::vector<int> short_gaps;
    const int even=(n/4)*2;
    const int a=n/4, b=n-1-a;
    const bool high=name=="last" || name=="right-two" || (name=="cross" && y);
    if (name.substr(0,4)=="run-") {
        // run-X-Y-K: move K consecutive gaps without changing their widths.
        name.remove_prefix(4);
        auto number=[&](bool last) {
            int value=0;
            const auto end=name.data()+name.size();
            const auto [p,ec]=std::from_chars(name.data(),end,value);
            if (ec!=std::errc{} || value<0 || (last ? p!=end : p==end || *p!='-'))
                throw std::invalid_argument("expected run-X-Y-K with nonnegative integers");
            if (!last) name.remove_prefix(p-name.data()+1);
            return value;
        };
        const int sx=number(false), sy=number(false), k=number(true);
        const int start=y ? sy : sx;
        if (k<1 || k>=n || start>n-k)
            throw std::invalid_argument("chain outside grid");
        for (int i=0; i<k; ++i) short_gaps.push_back(start+i);
    }
    else if (name=="first" || name=="last" || name=="cross") short_gaps={0};
    else if (name=="inner-even") short_gaps={even};
    else if (name=="inner-odd") short_gaps={even-1};
    else if (name=="ends") short_gaps={0,n-1};
    else if (name=="split") short_gaps={3,n-4};
    else if (name=="adjacent") short_gaps={even-1,even};
    else if (name=="left-two" || name=="right-two") short_gaps={0,1};
    else if (name=="shifted") short_gaps={even,even+1};
    else if (name=="x-two" || name=="y-two") {
        short_gaps={even-1};
        if ((name=="y-two")==y) short_gaps.push_back(even);
    }
    else if (name=="scattered") short_gaps={a,b};
    else if (name=="off-pair" || name=="weak-pair") {
        const auto start=y ? b-1 : a;
        short_gaps={start,start+1};
    } else if (name=="x-chain" || name=="y-chain") {
        short_gaps={a,b};
        if ((name=="y-chain")==y) short_gaps={a,a+1,a+2};
    } else if (name=="two-pairs") short_gaps={a,a+1,b-1,b};
    else if (name=="four-chain") short_gaps={a,a+1,a+2,a+3};
    else if (name=="x-extra" || name=="y-extra") {
        short_gaps={a,a+1,a+2};
        if ((name=="y-extra")==y) short_gaps.push_back(b);
    }
    else if (name=="edge-chain") short_gaps={0,1,2};
    else if (name=="offset-chain") {
        const int start=y ? b-2 : a;
        short_gaps={start,start+1,start+2};
    }
    else if (name=="triple") short_gaps={even-1,even,even+1};
    else throw std::invalid_argument("unknown pair layout");
    const double small=1./n/ratio;
    const int count=static_cast<int>(short_gaps.size());
    int used=0;
    std::vector<double> x(n+1);
    for (int i=1; i<n; ++i) {
        used+=std::find(short_gaps.begin(),short_gaps.end(),i-1)!=short_gaps.end();
        x[i]=small*used+(1-small*count)*(i-used)/(n-count);
    }
    x[n]=1;
    if (high) {
        std::reverse(x.begin(),x.end());
        for (auto& v : x) v=1-v;
    }
    return heat2d::Axis(std::move(x));
}
} // namespace accuracy
