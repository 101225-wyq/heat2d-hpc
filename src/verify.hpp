#pragma once
#include "heat2d/case.hpp"
#include <filesystem>
#include <fstream>
#include <string>

namespace heat2d {
template<class Integrator>
void verify(std::ostream& out, const std::filesystem::path& directory, Integrator integrate, int first_n = 16)
{
    out << "N,steps,dt,time,max_error,order\n" << std::setprecision(17);
    constexpr double end = 1.0 / 64;
    double previous = 0;
    for (int n = first_n; n <= 128; n *= 2) {
        const double h = 1.0 / n;
        const double dt = h * h / 8;
        const int steps = n * n / 8;
        if (steps * dt != end)
            throw std::runtime_error("mismatched end time");
        Field f = sine(n, 0);
        integrate(f, Diffusion(1, dt, h, h), steps);
        const double error = max_difference(f, sine(n, end));

        // Independent discrete eigenmode check. At the central node the
        // initial amplitude is one for all four even interval counts.
        const double g = 1 - std::pow(std::sin(pi / (2 * n)), 2);
        const double reference = std::abs(std::pow(g, steps) - std::exp(-2 * pi * pi * end));
        if (!(error > 0 && std::abs(error - reference) < 1e-12))
            throw std::runtime_error("error inconsistent with sine mode at N=" + std::to_string(n));

        out << n << ',' << steps << ',' << dt << ',' << end << ',' << error << ',';
        if (previous > 0) {
            const double order = std::log2(previous / error);
            if (!(order >= 1.9 && order <= 2.1))
                throw std::runtime_error("order outside [1.9,2.1]");
            out << order;
        }
        out << '\n';
        previous = error;
        if (n == 128 && !directory.empty()) {
            std::ofstream field;
            field.exceptions(std::ios::failbit | std::ios::badbit);
            field.open(directory / "field.csv");
            write_field(field, f);
            field.close();
        }
    }
}
}
