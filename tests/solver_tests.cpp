#include "heat2d/solver.hpp"
#include "check.hpp"
#include <cmath>
#include <limits>

int main()
{
    using namespace heat2d;
    const Diffusion r(1, 0.125, 1, 1);
    Field f(5, 5);
    f.set_inside(2, 2, 1);
    Field initial = f;
    advance(f, r, 0);
    CHECK(max_difference(f, initial) == 0);
    advance(f, r, 1);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) {
            const int d = std::abs(i - 2) + std::abs(j - 2);
            CHECK(f.at(i, j) == (d == 0 ? 0.5 : d == 1 ? 0.125 : 0.0));
        }
    advance(f, r, 1);
    CHECK(f.at(2, 2) == 0.3125);
    advance(initial, r, 2);
    CHECK(max_difference(f, initial) == 0);
    for (int i = 0; i < 5; ++i) {
        CHECK(f.at(i, 0) == 0 && f.at(i, 4) == 0);
        CHECK(f.at(0, i) == 0 && f.at(4, i) == 0);
    }

    Field rect(7, 5);
    rect.set_inside(3, 2, 1);
    advance(rect, Diffusion(2, 0.0625, 1, 2), 1);
    CHECK(rect.at(2, 2) == 0.125);
    CHECK(rect.at(3, 1) == 0.03125);
    CHECK(rect.at(3, 2) == 0.6875);
    Field small(3, 3);
    small.set_inside(1, 1, 1);
    advance(small, Diffusion(1, 0.25, 1, 1), 1);
    CHECK(small.at(1, 1) == 0);
    for (double dt : {0., -1., 0.25001, std::numeric_limits<double>::infinity(),
                      std::numeric_limits<double>::quiet_NaN()})
        must_throw<std::invalid_argument>([=] { Diffusion bad(1, dt, 1, 1); });
    must_throw<std::invalid_argument>([] { Diffusion bad(-1, 0.1, 1, 1); });
    must_throw<std::invalid_argument>([] { Diffusion bad(1, 0.1, 0, 1); });
    must_throw<std::invalid_argument>([&] { advance(f, r, -1); });
    must_throw<std::invalid_argument>([&] { max_difference(f, rect); });
}
