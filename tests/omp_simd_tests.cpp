#include "check.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/openmp.hpp"
#include "heat2d/simd.hpp"
#include <algorithm>
#include <iostream>
#include <omp.h>

int main()
{
    using namespace heat2d;
    const int p = omp_get_max_threads();
    const auto scalar = select_kernel("scalar");
    must_throw<std::invalid_argument>([] { select_omp("bad"); });
    int cases = 0;
    double worst = 0;
    for (auto name : {"omp", "local", "simd", "simd_local"}) {
        const auto run = select_omp(name);
        for (int nx : {1, 3, 4, 5, 6, 7, 257}) {
            for (int ny : {1, 7, 37}) {
                Field initial = experiment_field(nx, ny);
                initial.set_inside(nx, ny, -0.75);
                const auto r = experiment_rate(nx, ny);
                must_throw<std::invalid_argument>([&] { run(initial, r, -1); });
                for (int steps : {0, 1, 2, 9}) {
                    Field f = initial, ref = initial;
                    const auto* expected = steps % 2 ? f.next() : f.exchange_data();
                    scalar(ref, r, steps);
                    CHECK(run(f, r, steps) == p);
                    CHECK(f.current() == expected);
                    // Check both time levels, including every boundary cell.
                    for (int k = 0; k < 2; ++k) {
                        const double diff = max_difference(f, ref);
                        CHECK(diff <= 1e-12);
                        worst = std::max(worst, diff);
                        f.swap_buffers();
                        ref.swap_buffers();
                    }
                    ++cases;
                }
            }
        }
    }
    std::cout << "threads=" << p << " cases=" << cases << " max_abs_diff=" << worst << '\n';
}
