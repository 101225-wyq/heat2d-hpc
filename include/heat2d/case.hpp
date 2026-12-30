#pragma once
#include "heat2d/solver.hpp"
#include <charconv>
#include <cmath>
#include <iomanip>
#include <ostream>
#include <stdexcept>
#include <string_view>

namespace heat2d {
// Nearest binary64 value. Global verification modes need this at
// constant initialization time, before any dynamic math-library calls.
inline constexpr double pi = 0x1.921fb54442d18p+1;

inline Field sine(int n, double time)
{
    Field f(n + 1, n + 1);
    const double decay = std::exp(-2 * pi * pi * time);
    for (int j = 1; j < n; ++j)
        for (int i = 1; i < n; ++i)
            f.set_inside(i, j, decay * std::sin(pi * i / n) * std::sin(pi * j / n));
    return f;
}

inline void write_field(std::ostream& out, const Field& f)
{
    out << "i,j,u\n" << std::setprecision(17);
    for (int j = 0; j < f.rows(); ++j)
        for (int i = 0; i < f.cols(); ++i)
            out << i << ',' << j << ',' << f.at(i, j) << '\n';
}

inline Field initial_field(std::string_view mode, int n)
{
    if (n < 2 || n > 8192)
        throw std::invalid_argument("expected 2..8192 intervals");
    if (mode == "sine")
        return sine(n, 0);
    if (mode != "pulse")
        throw std::invalid_argument("expected sine or pulse");
    Field f(n + 1, n + 1);
    f.set_inside(n / 2, n / 2, 1);
    return f;
}

template<class T>
T parse(std::string_view arg)
{
    T value{};
    auto result = std::from_chars(arg.begin(), arg.end(), value);
    if (result.ec != std::errc{} || result.ptr != arg.end())
        throw std::invalid_argument("invalid number");
    return value;
}
}
