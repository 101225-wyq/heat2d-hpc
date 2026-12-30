#include "heat2d/solver.hpp"
#include "team_counters.hpp"
#include <iostream>
#include <string>
#include <valgrind/cachegrind.h>

// A single isolated slab. The same row function and explicit Euler coefficients
// are used for every depth, including the ordinary sweep at depth 1.
int main(int argc, char** argv)
{
    using namespace heat2d;
    if (argc != 3) return 2;
    const int depth = std::stoi(argv[1]);
    const bool pmu = std::string(argv[2]) == "pmu";
    if (!(depth == 1 || depth == 2 || depth == 4 || depth == 8) ||
        (!pmu && std::string(argv[2]) != "sim")) return 2;
    constexpr int nx=2048, ny=256, steps=16;
    const Diffusion r(1., .2, 1., 1.);
    Field field(nx+2, ny+2);
    for (int j=1; j<=ny; ++j)
        for (int i=1; i<=nx; ++i)
            field.set_inside(i,j, (i*13+j*31+i*j)%127 / 127.);
    Field reference=field;
    try {
        TeamCounters counters(1, pmu);
        counters.start();
        CACHEGRIND_START_INSTRUMENTATION;
        advance_blocked(field, r, steps, depth);
        CACHEGRIND_STOP_INSTRUMENTATION;
        counters.stop();
        if (pmu) {
            for (auto value : counters.values(0)) std::cout << value << ',';
        }
    } catch (const std::system_error& e) {
        std::cerr << e.what() << '\n';
        return 3;
    }
    advance(reference, r, steps);
    for (int layer=0; layer<2; ++layer) {
        const double diff=max_difference(field, reference);
        if (diff != 0) return 4;
        std::cout << diff << (layer ? '\n' : ',');
        field.swap_buffers();
        reference.swap_buffers();
    }
}
