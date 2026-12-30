// Optional Linux-only probe. No perf executable or system-wide tracing.
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#ifdef HEAT2D_SIMD_PROBE
#include "heat2d/simd.hpp"
#endif
#include <linux/perf_event.h>
#include <sys/ioctl.h>
#include <sys/syscall.h>
#include <unistd.h>
#include <cerrno>
#include <cstdint>
#include <iostream>
#include <system_error>

namespace {
struct Group {
    int fds[4] = {-1, -1, -1, -1};
    ~Group() { for (int fd : fds) if (fd >= 0) close(fd); }

    void open_events()
    {
        constexpr int events[] = {PERF_COUNT_HW_CPU_CYCLES, PERF_COUNT_HW_INSTRUCTIONS,
                                  PERF_COUNT_HW_CACHE_REFERENCES, PERF_COUNT_HW_CACHE_MISSES};
        perf_event_attr attr{};
        attr.type = PERF_TYPE_HARDWARE;
        attr.size = sizeof(attr);
        attr.disabled = attr.exclude_kernel = attr.exclude_hv = 1;
        attr.read_format = PERF_FORMAT_GROUP | PERF_FORMAT_TOTAL_TIME_ENABLED
                         | PERF_FORMAT_TOTAL_TIME_RUNNING;
        for (int i = 0; i < 4; ++i) {
            attr.config = events[i];
            // pid=0, cpu=-1 counts only the calling thread on any CPU.
            fds[i] = static_cast<int>(syscall(SYS_perf_event_open, &attr, 0, -1,
                                              fds[0], PERF_FLAG_FD_CLOEXEC));
            if (fds[i] < 0)
                throw std::system_error(errno, std::generic_category(), "perf_event_open");
        }
    }

    void control(unsigned long action) const
    {
        if (ioctl(fds[0], action, PERF_IOC_FLAG_GROUP) < 0)
            throw std::system_error(errno, std::generic_category(), "perf ioctl");
    }
};
}

int main(int argc, char** argv) try
{
    using namespace heat2d;
#ifdef HEAT2D_SIMD_PROBE
    if (argc != 4)
        throw std::invalid_argument("usage: simd_probe N steps kernel");
    const int n = parse<int>(argv[1]), steps = parse<int>(argv[2]);
    if (steps < 1)
        throw std::invalid_argument("require steps > 0");
    const std::string_view variant = argv[3];
    const auto kernel = select_kernel(variant);
#else
    if (argc != 4)
        throw std::invalid_argument("usage: cache_probe N steps depth");
    const int n = parse<int>(argv[1]), steps = parse<int>(argv[2]), depth = parse<int>(argv[3]);
    if (steps < 1 || depth < 0)
        throw std::invalid_argument("require steps > 0 and depth >= 0");
#endif
    const auto r = experiment_rate(n, n);
    const Field initial = experiment_field(n, n);
    Field expected = initial, f = initial;
#ifdef HEAT2D_SIMD_PROBE
    select_kernel("scalar")(expected, r, steps);
    auto run = [&] { kernel(f, r, steps); };
#else
    advance(expected, r, steps);
    auto run = [&] {
        if (depth == 0)
            advance(f, r, steps);
        else
            advance_blocked(f, r, steps, depth);
    };
#endif
    run(); // Warm up outside the counter region.
    f = initial;
    Group group;
    group.open_events();
    group.control(PERF_EVENT_IOC_ENABLE);
    run();
    group.control(PERF_EVENT_IOC_DISABLE);

    // Reject multiplexed or empty observations rather than estimating counts.
    std::uint64_t data[7]{};
    if (read(group.fds[0], data, sizeof(data)) != sizeof(data) || data[0] != 4 ||
        data[1] == 0 || data[1] != data[2] || data[3] == 0 || data[4] == 0)
        throw std::runtime_error("incomplete or multiplexed hardware counter group");
    const double diff = max_difference(expected, f);
    if (diff > 1e-12)
        throw std::runtime_error("result differs from serial");
#ifdef HEAT2D_SIMD_PROBE
    std::cout << "n,steps,variant";
#else
    std::cout << "n,steps,depth";
    const int variant = depth;
#endif
    std::cout << ",enabled_ns,running_ns,cycles,instructions,cache_references,cache_misses,max_abs_diff\n"
              << n << ',' << steps << ',' << variant;
    for (int i = 1; i <= 6; ++i)
        std::cout << ',' << data[i];
    std::cout << ',' << std::setprecision(17) << diff << '\n';
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
