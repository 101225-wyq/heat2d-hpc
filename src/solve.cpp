#include "verify.hpp"
#include "heat2d/case.hpp"
#ifdef HEAT2D_SIMD
#include "heat2d/simd.hpp"
#endif
#ifdef HEAT2D_USE_OMP
#include "heat2d/openmp.hpp"
#endif
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
using namespace heat2d;
namespace fs = std::filesystem;
struct Integrator {
#ifdef HEAT2D_USE_OMP
    OmpKernel parallel = advance_omp;
#else
    int option = 0;
#endif
#ifdef HEAT2D_SIMD
    Kernel kernel = advance;
#endif

    void operator()(Field& f, Diffusion r, int steps) const
    {
#ifdef HEAT2D_USE_OMP
        parallel(f, r, steps);
#else
        if (option)
            advance_blocked(f, r, steps, option);
        else
#ifdef HEAT2D_SIMD
            kernel(f, r, steps);
#else
            advance(f, r, steps);
#endif
#endif
    }
};
}

int main(int argc, char** argv) try
{
    Integrator integrate;
#ifdef HEAT2D_USE_OMP
    if (argc > 1 && std::string_view(argv[1]).substr(0, 2) == "--") {
        const auto flag = std::string_view(argv[1]).substr(2);
        integrate.parallel = select_omp(flag == "simd-local" ? "simd_local" : flag);
        ++argv;
        --argc;
    }
#else
#ifdef HEAT2D_SIMD
    if (argc > 2 && std::string_view(argv[1]) == "--kernel") {
        integrate.kernel = select_kernel(argv[2]);
        argv += 2;
        argc -= 2;
    } else
#endif
    if (argc > 2 && std::string_view(argv[1]) == "--depth") {
        integrate.option = parse<int>(argv[2]);
        if (integrate.option < 1)
            throw std::invalid_argument("depth must be positive");
        argv += 2;
        argc -= 2;
    }
#endif
    const std::string_view mode = argc > 1 ? argv[1] : "";
    if (mode == "verify" && argc == 2) {
        verify(std::cout, {}, integrate);
    } else if (mode == "verify" && argc == 3) {
        const fs::path dir(argv[2]);
        fs::create_directories(dir);
        std::ofstream table;
        table.exceptions(std::ios::failbit | std::ios::badbit);
        table.open(dir / "convergence.csv");
        verify(table, dir, integrate);
        table.close();
    } else if ((mode == "pulse" || mode == "sine") && argc == 5) {
        const int n = parse<int>(argv[2]);
        const int steps = parse<int>(argv[3]);
        const double dt = parse<double>(argv[4]);
        if (n < 2 || n > 8192 || steps < 0)
            throw std::invalid_argument("require 2 <= N <= 8192 and steps >= 0");
        const Diffusion r(1, dt, 1.0 / n, 1.0 / n);
        Field f = initial_field(mode, n);
        integrate(f, r, steps);
        write_field(std::cout, f);
    } else {
        throw std::invalid_argument("expected verify [DIR] | (pulse|sine) N steps dt");
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
