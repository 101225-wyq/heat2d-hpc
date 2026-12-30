#include "check.hpp"
#include "heat2d/experiment.hpp"

int main()
{
    using namespace heat2d;
    for (int nx : {1, 2, 7, 32, 257}) {
        for (int ny : {1, 3, 16, 37}) {
            const auto r = experiment_rate(nx, ny);
            Field initial = experiment_field(nx, ny);
            initial.set_inside(nx, 1, -2.0);
            for (int steps : {0, 1, 2, 3, 7, 8, 17}) {
                Field ref = initial;
                advance(ref, r, steps);
                for (int depth : {1, 2, 3, 4, 8, 32}) {
                    Field f = initial;
                    auto* expected = steps % 2 ? f.next() : f.exchange_data();
                    advance_blocked(f, r, steps, depth);
                    CHECK(f.current() == expected);
                    CHECK(max_difference(f, ref) <= 1e-12);
                    Field continued = ref;
                    advance(continued, r, 1);
                    advance_blocked(f, r, 1, depth);
                    CHECK(max_difference(f, continued) <= 1e-12);
                }
            }
        }
    }
    Field f(3, 3);
    auto r = experiment_rate(1, 1);
    must_throw<std::invalid_argument>([&] { advance_blocked(f, r, -1, 4); });
    must_throw<std::invalid_argument>([&] { advance_blocked(f, r, 1, 0); });
}
