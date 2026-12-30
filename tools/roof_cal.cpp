#include "heat2d/case.hpp"
#include <algorithm>
#include <chrono>
#include <immintrin.h>
#include <iostream>
#include <vector>

namespace {
// Independent, register-resident recurrences. Keep the factor opaque to GCC
// even when using 1 for an exact oracle. Each iteration does 10 * 4 * 2 FLOP.
__attribute__((noipa, target("avx2")))
void arithmetic(double* result, int passes, double factor)
{
    __m256d x[10];
    const auto a = _mm256_set1_pd(factor);
    const auto b = _mm256_set1_pd(1.0);
#pragma GCC unroll 10
    for (int j = 0; j < 10; ++j)
        x[j] = _mm256_set1_pd(j);
    for (int p = 0; p < passes; ++p) {
#pragma GCC unroll 10
        for (int j = 0; j < 10; ++j)
            x[j] = _mm256_add_pd(_mm256_mul_pd(x[j], a), b);
    }
#pragma GCC unroll 10
    for (int j = 0; j < 10; ++j)
        _mm256_storeu_pd(result + 4*j, x[j]);
}

__attribute__((noipa, target("avx2")))
void stream(const double* __restrict__ src, double* __restrict__ dst, int n)
{
    for (int i = 0; i < n; ++i)
        dst[i] = src[i] + 1;
}
}

int main(int argc, char** argv) try
{
    if (argc != 5)
        throw std::invalid_argument("usage: heat2d_roof compute|stream count passes repeats");
    const std::string_view mode = argv[1];
    const bool compute = mode == "compute";
    const int n = heat2d::parse<int>(argv[2]);
    const int passes = heat2d::parse<int>(argv[3]);
    const int repeats = heat2d::parse<int>(argv[4]);
    if ((compute ? n != 40 : mode != "stream" || n < 1 || n > 8194*8194) ||
        passes < 1 || repeats < 1 || repeats > 10000)
        throw std::invalid_argument("invalid calibration parameters");
    if (!__builtin_cpu_supports("avx2"))
        throw std::runtime_error("calibration requires AVX2");

    using Clock = std::chrono::steady_clock;
    std::vector<double> src(n), dst(n);
    const long long work = (compute ? 2LL : 16LL) * n * passes;
    std::cout << "mode,count,passes,repeat,seconds,work,rate,max_abs_diff\n" << std::setprecision(17);
    for (int trial = 0; trial <= repeats; ++trial) {
        for (int i = 0; i < n; ++i)
            src[i] = i;
        std::fill(dst.begin(), dst.end(), -1);
        const auto start = Clock::now();
        if (compute) {
            arithmetic(src.data(), passes, 1.0);
        } else {
            for (int p = 0; p < passes; ++p) {
                stream(src.data(), dst.data(), n);
                src.swap(dst);
            }
        }
        const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
        for (int i = 0; i < n; ++i) {
            const double expected = double(passes) + (compute ? i / 4 : i);
            if (src[i] != expected || (!compute && dst[i] != expected - 1))
                throw std::runtime_error("calibration mismatch");
        }
        if (!(seconds > 0))
            throw std::runtime_error("bad duration");
        if (trial)
            std::cout << mode << ',' << n << ',' << passes << ',' << trial << ',' << seconds
                      << ',' << work << ',' << work / seconds / 1e9 << ",0\n";
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
