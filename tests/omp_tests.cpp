#include <algorithm>
#include "check.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/openmp.hpp"
#include <iostream>
#include <omp.h>

int main()
{
    using namespace heat2d;
    const int requested = omp_get_max_threads();
    double worst = 0;
    for (int ny : {1, 7, 31}) {
        constexpr int nx = 23;
        const auto r = experiment_rate(nx, ny);
        for (int steps : {0, 1, 2, 17}) {
            Field reference = experiment_field(nx, ny);
            reference.set_inside(3, 1, 2);
            Field result = reference;
            Field local = reference;
            advance(reference, r, steps);
            CHECK(advance_omp(result, r, steps) == requested);
            CHECK(advance_omp_local(local, r, steps) == requested);
            const double diff = std::max(max_difference(result, reference),
                                         max_difference(local, reference));
            CHECK(diff <= 1e-12);
            if (diff > worst)
                worst = diff;
        }
    }
    std::cout << "threads=" << requested << " max_abs_diff=" << worst << '\n';
}
