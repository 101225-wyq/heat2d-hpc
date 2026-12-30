#pragma once
#include <stdexcept>
#ifdef __linux__
#include <sys/resource.h>
#endif

namespace heat2d::distributed {
// Process totals include the OpenMP workers. No clock or syscall in the row loop.
struct SolveUsage {
    double cpu, voluntary, involuntary, minor, major;
};

inline SolveUsage usage()
{
#ifdef __linux__
    rusage x{};
    if (getrusage(RUSAGE_SELF, &x))
        throw std::runtime_error("getrusage failed");
    const auto seconds = [](timeval v) { return v.tv_sec + v.tv_usec*1e-6; };
    return {seconds(x.ru_utime) + seconds(x.ru_stime), double(x.ru_nvcsw),
            double(x.ru_nivcsw), double(x.ru_minflt), double(x.ru_majflt)};
#else
    throw std::runtime_error("stability measurements require Linux getrusage");
#endif
}
}
