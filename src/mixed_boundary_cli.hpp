#pragma once
#include "heat2d/case.hpp"
#include "heat2d/mixed.hpp"

namespace heat2d {
inline Boundary parse_side(std::string_view spec)
{
    const auto code = spec.substr(0,2);
    if (code=="D:") return Dirichlet{parse<double>(spec.substr(2))};
    if (code=="N:") return NormalGradient{parse<double>(spec.substr(2))};
    if (code=="R:") {
        const auto rest = spec.substr(2);
        const auto pos = rest.find(':');
        if (pos!=rest.npos)
            return Convection{parse<double>(rest.substr(0,pos)),parse<double>(rest.substr(pos+1))};
    }
    throw std::invalid_argument("expected D:T, N:outward_gradient or R:h:ambient");
}
} // namespace heat2d
