#include "heat2d/case.hpp"
#include "heat2d/robin.hpp"
#include "wall_verify.hpp"
#include <algorithm>
#include <iostream>

namespace {
using namespace heat2d;

// With a common ambient, each shifted cosine satisfies two different
// Robin conditions. The four phases choose h independently of the grid.
constexpr double ambient = 20, conductivity = 2;
constexpr double ax = pi/2, ay = pi/3, px = pi/6, py = pi/12;
const Robin eigen_bc{{conductivity*ax*std::tan(px),ambient},
                      {conductivity*ax*std::tan(ax-px),ambient},
                      {conductivity*ay*std::tan(py),ambient},
                      {conductivity*ay*std::tan(ay-py),ambient}};

Field mode(int n, double time)
{
    Field f(n+1,n+1);
    const double amplitude = 40*std::exp(-(ax*ax+ay*ay)*time);
    for (int j=0; j<=n; ++j)
        for (int i=0; i<=n; ++i)
            f.exchange_data()[j*(n+1)+i] = ambient + amplitude*
                std::cos(ax*i/n-px)*std::cos(ay*j/n-py);
    return f;
}

void verify()
{
    detail::verify_wall_mode(mode, [&](Field& f, int steps, double dt, double dx) {
        advance_robin(f,steps,1,conductivity,dt,dx,dx,eigen_bc);
    });
}

int intervals(const char* arg)
{
    const int n = parse<int>(arg);
    if (n<2 || n>8192) throw std::invalid_argument("expected 2..8192 intervals");
    return n;
}
}

int main(int argc, char** argv)
{
    using namespace heat2d;
    try {
        std::cout << std::setprecision(17);
        const std::string_view op = argc>1 ? argv[1] : "";
        if (argc==2 && op=="verify") {
            verify();
        } else if (argc==7 && op=="limit") {
            const double dx = 1.0/intervals(argv[2]);
            const Robin bc{{parse<double>(argv[3]),0},{parse<double>(argv[4]),0},
                           {parse<double>(argv[5]),0},{parse<double>(argv[6]),0}};
            std::cout << robin_dt_limit(1,1,dx,dx,bc) << '\n';
        } else if (argc==14 && op=="uniform") {
            const int n = intervals(argv[2]), steps = parse<int>(argv[3]);
            const double dx = 1.0/n, dt = parse<double>(argv[4]), initial = parse<double>(argv[5]);
            if (!std::isfinite(initial)) throw std::invalid_argument("non-finite initial temperature");
            const auto face = [&](int idx) {
                return Convection{parse<double>(argv[idx]),parse<double>(argv[idx+1])};
            };
            const Robin bc{face(6),face(8),face(10),face(12)};
            const double limit = robin_dt_limit(1,1,dx,dx,bc);
            if (steps<0 || !(dt>0 && dt<=limit)) {
                std::cerr << std::setprecision(17) << "expected steps >= 0 and 0 < dt <= " << limit << '\n';
                return 1;
            }
            Field f(n+1,n+1);
            std::fill_n(f.exchange_data(),(n+1)*(n+1),initial);
            advance_robin(f,steps,1,1,dt,dx,dx,bc);
            write_field(std::cout,f);
        } else {
            throw std::invalid_argument("verify | limit N hL hR hB hT | uniform N steps dt T0 hL TL hR TR hB TB hT TT");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
