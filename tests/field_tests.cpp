#include "check.hpp"
#include "heat2d/field.hpp"
#include <limits>

int main()
{
    using heat2d::Field;
    for (int n : {-1, 0, 1, 2}) {
        must_throw<std::invalid_argument>([=] { Field bad(n, 3); });
        must_throw<std::invalid_argument>([=] { Field bad(3, n); });
    }
    for (int width : {3, 4, 5}) {
        Field f(width, 3);
        must_throw<std::out_of_range>([&] { f.at(width, 0); });
        must_throw<std::out_of_range>([&] { f.set_inside(0, 1, 1); });
        must_throw<std::invalid_argument>([&] {
            f.set_inside(1, 1, std::numeric_limits<double>::infinity());
        });
        const double* old = f.current();
        double* dest = f.next();
        CHECK(old != dest);
        for (int i = 1; i < width - 1; ++i) {
            f.set_inside(i, 1, i);
            dest[width + i] = 10 * i;
            CHECK(f.at(i, 1) == i);
        }
        for (int pass = 0; pass < 2; ++pass) {
            f.swap_buffers();
            CHECK(f.current() == (pass == 0 ? dest : old));
            for (int j = 0; j < 3; ++j)
                for (int i = 0; i < width; ++i) {
                    const bool inside = j == 1 && i > 0 && i < width - 1;
                    CHECK(f.at(i, j) == (inside ? (pass == 0 ? 10 : 1) * i : 0));
                }
        }
    }
}
