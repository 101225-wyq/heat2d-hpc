#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/openmp.hpp"
#include "heat2d/simd.hpp"
#include <algorithm>
#include <chrono>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <sched.h>
#include <string>
#include <vector>

int stream_passes(double*, double*, int, int);

namespace {
// Verify singleton affinity masks in separate regions outside the timer.
std::string placement(int p)
{
    std::vector<int> cpus(p, -1);
    #pragma omp parallel default(none) shared(cpus) firstprivate(p)
    {
        cpu_set_t mask;
        const int cpu = sched_getcpu();
        if (omp_get_num_threads() == p && cpu >= 0 && cpu < CPU_SETSIZE &&
            sched_getaffinity(0, sizeof(mask), &mask) == 0 &&
            CPU_COUNT(&mask) == 1 && CPU_ISSET(cpu, &mask))
            cpus[omp_get_thread_num()] = cpu;
    }
    std::string result;
    for (int cpu : cpus) {
        if (cpu < 0)
            throw std::runtime_error("expected a pinned CPU per worker and the requested team");
        if (!result.empty())
            result += '|';
        result += std::to_string(cpu);
    }
    return result;
}
}

int main(int argc, char** argv) try
{
    using namespace heat2d;
    using Clock = std::chrono::steady_clock;
    if (argc != 5)
        throw std::invalid_argument("usage: heat2d_omp_scale n steps threads serial|parallel");
    const int n = parse<int>(argv[1]), count = parse<int>(argv[2]), p = parse<int>(argv[3]);
    const std::string_view mode = argv[4];
    const bool serial = mode == "serial";
    if (count < 1 || p < 1 || p > CPU_SETSIZE || (serial ? p != 1 : mode != "parallel"))
        throw std::invalid_argument("invalid run parameters");
    const auto r = experiment_rate(n, n);
    const auto initial = experiment_field(n, n);
    Field expected = initial, f = initial;
    select_kernel("scalar")(expected, r, count);
    if (!(expected.at(n/2+1, n/2+1) > 0))
        throw std::runtime_error("decayed reference");
    const std::vector<std::string_view> names = serial
        ? std::vector<std::string_view>{"auto256", "auto256_blocked8"}
        : std::vector<std::string_view>{"omp", "local", "simd", "simd_local", "stream"};
    if (!__builtin_cpu_supports("avx2"))
        throw std::runtime_error("AVX2 required");
    const int size = (n+2)*(n+2);
    std::vector<double> a(serial ? 0 : size), b(a.size());
    const auto cpus = placement(p);
    std::cout << "n,steps,threads,cpus,variant,repeat,position,seconds,max_abs_diff\n"
              << std::setprecision(17);
    for (int trial = 0; trial <= 5; ++trial) {
        for (std::size_t pos = 0; pos < names.size(); ++pos) {
            const auto v = names[(pos + trial) % names.size()];
            const bool stream = v == "stream";
            auto sk = serial ? select_kernel(v) : nullptr;
            auto pk = serial || stream ? nullptr : select_omp(v);
            if (stream) {
                std::iota(a.begin(), a.end(), 0.0);
                std::fill(b.begin(), b.end(), -1.0);
            } else {
                f = initial;
            }
            int threads = 1;
            const auto start = Clock::now();
            if (stream)
                threads = stream_passes(a.data(), b.data(), size, count);
            else if (serial)
                sk(f, r, count);
            else
                threads = pk(f, r, count);
            const double sec = std::chrono::duration<double>(Clock::now() - start).count();
            if (!(sec > 0) || threads != p)
                throw std::runtime_error("wrong team size or timing");
            double diff = 0;
            if (stream) {
                for (int i = 0; i < size; ++i) {
                    const double last = double(i) + count;
                    if (a[i] != last - count%2 || b[i] != last - (1-count%2))
                        throw std::runtime_error("stream mismatch");
                }
            } else {
                diff = max_difference(expected, f);
                if (!(diff <= 1e-12))
                    throw std::runtime_error("scalar mismatch");
            }
            if (trial)
                std::cout << n << ',' << count << ',' << threads << ',' << cpus << ',' << v
                          << ',' << trial << ',' << pos+1 << ',' << sec << ',' << diff << '\n';
        }
    }
    if (placement(p) != cpus)
        throw std::runtime_error("affinity changed");
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
