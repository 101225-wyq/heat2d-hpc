#include <charconv>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {
int positive(std::string_view text)
{
    int n = 0;
    auto result = std::from_chars(text.begin(), text.end(), n);
    if (result.ec != std::errc{} || result.ptr != text.end() || n <= 0)
        throw std::invalid_argument("expected a positive integer");
    return n;
}
}

int main(int argc, char** argv) try
{
    if (argc != 4)
        throw std::invalid_argument("usage: heat2d_triad N PASSES REPEATS");
    const int n = positive(argv[1]), passes = positive(argv[2]), repeats = positive(argv[3]);
    std::vector<double> a(n), b(n), c(n);
    constexpr double scale = 0.5;
    const double logical_bytes = 3.0 * sizeof(double) * n * passes;
    using Clock = std::chrono::steady_clock;
    std::cout << "n,passes,threads,repeat,seconds,logical_gbps,max_abs_diff\n"
              << std::setprecision(17);
    for (long long trial = 0; trial <= repeats; ++trial) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            a[i] = 0;
            b[i] = 1 + i % 17;
            c[i] = 1 + i % 127;
        }
        int threads = 0;
        const auto start = Clock::now();
        #pragma omp parallel default(none) shared(a, b, c, threads) firstprivate(n, passes, scale)
        {
            #pragma omp master
            threads = omp_get_num_threads();
            double* dest = a.data();
            double* src = b.data();
            for (int pass = 0; pass < passes; ++pass) {
                #pragma omp for schedule(static)
                for (int i = 0; i < n; ++i)
                    dest[i] = src[i] + scale * c[i];
                // Private pointers. The next sweep consumes this sweep's output.
                std::swap(src, dest);
            }
        }
        const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
        if (!(seconds > 0))
            throw std::runtime_error("increase the number of passes");
        const auto& last = passes % 2 ? a : b;
        for (int i = 0; i < n; ++i) {
            // All values are exact multiples of 1/2, including for INT_MAX passes.
            const double expected = 1 + i % 17 + passes * scale * (1 + i % 127);
            if (last[i] != expected)
                throw std::runtime_error("triad output mismatch");
        }
        if (trial > 0)
            std::cout << n << ',' << passes << ',' << threads << ',' << trial << ','
                      << seconds << ',' << logical_bytes / seconds / 1e9 << ",0\n";
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
