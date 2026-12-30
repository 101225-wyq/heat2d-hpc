#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/simd.hpp"
#include <chrono>
#include <iostream>
#include <iterator>

int main(int argc, char** argv) try
{
    using namespace heat2d;
    const bool confirm = argc == 5 && std::string_view(argv[4]) == "--confirm";
    if (argc != 4 && !confirm)
        throw std::invalid_argument("usage: heat2d_worksets N steps repeats [--confirm]");
    const int n = parse<int>(argv[1]), steps = parse<int>(argv[2]), repeats = parse<int>(argv[3]);
    if (steps < 1 || repeats < 1 || repeats > 10000)
        throw std::invalid_argument("invalid steps or repeats");

    const auto r = experiment_rate(n, n);
    const Field initial = experiment_field(n, n);
    Field expected = initial, f = initial;
    select_kernel("scalar")(expected, r, steps);
    if (!(expected.at(n/2+1, n/2+1) > 0))
        throw std::runtime_error("reference field has decayed to zero");

    using Clock = std::chrono::steady_clock;
    // Keep the primary six-way experiment reproducible. The longer
    // confirmation compares both widths and both schedules in reverse order.
    constexpr std::string_view primary[] = {"scalar", "baseline", "auto256", "avx2",
                                             "blocked8", "avx2_blocked8"};
    constexpr std::string_view extended[] = {"avx2_blocked8", "auto256_blocked8", "blocked8",
                                              "avx2", "auto256", "baseline"};
    constexpr int count = std::size(primary);
    static_assert(std::size(primary) == std::size(extended));
    const auto& names = confirm ? extended : primary;
    std::cout << "n,steps,variant,repeat,position,seconds,max_abs_diff\n" << std::setprecision(17);
    for (int trial = 0; trial <= repeats; ++trial) {
        for (int pos = 0; pos < count; ++pos) {
            const auto name = names[(pos + trial) % count];
            auto kernel = select_kernel(name);
            f = initial;
            const auto start = Clock::now();
            kernel(f, r, steps);
            const double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
            const double diff = max_difference(f, expected);
            if (!(elapsed > 0 && diff <= 1e-12))
                throw std::runtime_error("invalid duration or mismatch against scalar");
            if (trial > 0)
                std::cout << n << ',' << steps << ',' << name << ',' << trial << ','
                          << pos+1 << ',' << elapsed << ',' << diff << '\n';
        }
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
