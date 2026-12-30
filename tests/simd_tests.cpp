#include "heat2d/simd.hpp"
#include "check.hpp"
#include <algorithm>
#include <iostream>
#include <random>

int main()
{
    using namespace heat2d;
    must_throw<std::invalid_argument>([] { select_kernel("unknown"); });
    std::mt19937 generator(713);
    std::uniform_real_distribution<double> temperature(-2, 3);
    const Diffusion rate(1, 0.125, 1, 2);
    std::size_t cases = 0;
    double worst = 0;
    for (int nx : {1, 2, 3, 4, 5, 6, 7, 8, 9, 31, 127, 256, 257}) {
        for (int ny : {1, 2, 7, 13}) {
            Field initial(nx + 2, ny + 2);
            for (int j = 1; j <= ny; ++j)
                for (int i = 1; i <= nx; ++i)
                    initial.set_inside(i, j, temperature(generator));
            for (int steps : {0, 1, 2, 7, 8, 9, 35}) {
                Field reference = initial;
                select_kernel("scalar")(reference, rate, steps);
                for (auto name : variants) {
                    Field f = initial;
                    auto* expected = steps % 2 ? f.next() : f.exchange_data();
                    auto run = select_kernel(name);
                    run(f, rate, steps);
                    CHECK(f.current() == expected);
                    const double delta = max_difference(reference, f);
                    CHECK(delta <= 1e-12);
                    worst = std::max(worst, delta);
                    for (int j = 0; j < f.rows(); ++j)
                        CHECK(f.at(0, j) == 0 && f.at(nx + 1, j) == 0);
                    for (int i = 0; i < f.cols(); ++i)
                        CHECK(f.at(i, 0) == 0 && f.at(i, ny + 1) == 0);
                    ++cases;
                }
            }
        }
    }
    for (auto name : variants) {
        Field f(5, 5);
        auto run = select_kernel(name);
        must_throw<std::invalid_argument>([&] { run(f, rate, -1); });
        f.set_inside(2, 2, 1);
        run(f, Diffusion(1, 0.25, 1, 1), 1);
        CHECK(f.at(2, 2) == 0 && f.at(1, 2) == 0.25 && f.at(2, 3) == 0.25);
    }
    std::cout << "cases=" << cases << " max_abs_diff=" << worst << '\n';
}
