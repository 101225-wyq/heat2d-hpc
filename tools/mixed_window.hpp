#pragma once
// Only the Linux diagnostic target reads these counters. Sample the
// endpoints of one contiguous window, never a system call per stencil.
#include <cstdint>
#include <sys/resource.h>
#include <time.h>

namespace heat2d::bench {
inline int window_start(int phase) { return phase*80/7; }
inline std::uint64_t posting[96][3]{}; // after receives, first send, pre-sweep

struct alignas(64) WindowUsage {
    using Tick=std::uint64_t;
    Tick counts[4]{};
    Tick wall=0, cpu=0;
    rusage previous{};
    static Tick now(clockid_t id)
    {
        timespec ts{};
        if (clock_gettime(id,&ts)) return 0;
        return Tick(ts.tv_sec)*1000000000ULL+ts.tv_nsec;
    }
    void begin()
    {
        *this=WindowUsage{};
        if (getrusage(RUSAGE_THREAD,&previous)) return;
        wall=now(CLOCK_MONOTONIC);
        cpu=now(CLOCK_THREAD_CPUTIME_ID);
    }
    void finish()
    {
        const auto stop=now(CLOCK_THREAD_CPUTIME_ID);
        const auto end=now(CLOCK_MONOTONIC);
        rusage after{};
        // A failed read leaves zero wall/cpu, rejected on replay.
        if (!cpu || !wall || end<=wall || stop<=cpu || getrusage(RUSAGE_THREAD,&after)) return;
        counts[0]=end-wall;
        counts[1]=stop-cpu;
        counts[2]=after.ru_nvcsw-previous.ru_nvcsw;
        counts[3]=after.ru_nivcsw-previous.ru_nivcsw;
    }
};
inline WindowUsage usage[2];
} // namespace heat2d::bench
