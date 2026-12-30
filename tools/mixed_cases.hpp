#pragma once
#include "heat2d/case.hpp"
#include "heat2d/mixed.hpp"

namespace heat2d::bench {
inline Mixed walls(std::string_view layout)
{
    const Dirichlet fixed{20};
    const NormalGradient bottom{4};
    const Convection right{2,0}, top{2,10};
    if (layout=="DDDD") return {fixed,fixed,fixed,fixed};
    if (layout=="NNNN") return {NormalGradient{2},NormalGradient{-4},bottom,NormalGradient{-1}};
    if (layout=="RRRR") return {Convection{2,40},right,Convection{2,30},top};
    if (layout=="DRNR") return {fixed,right,bottom,top};
    // Rotate DRNR counterclockwise with the same physical parameters.
    if (layout=="RNDR") return {top,bottom,fixed,right};
    throw std::invalid_argument("invalid benchmark layout");
}

inline Field initial(int n)
{
    auto field=sine(n,0);
    for (int p=0; p<(n+1)*(n+1); ++p)
        field.exchange_data()[p]=20+40*field.current()[p];
    return field;
}
} // namespace heat2d::bench
