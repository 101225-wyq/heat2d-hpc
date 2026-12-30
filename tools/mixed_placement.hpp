#pragma once
#include "heat2d/case.hpp"
#include <array>
#include <omp.h>
#include <sched.h>

namespace heat2d::bench {
// Linux benchmark and heat audit share the same rank-major placement.
constexpr int cores=8;
struct Team {
    int rank, ranks, threads;
    std::array<int,cores> cpus;
};

inline void parse_cpus(Team& team, char** list)
{
    for (int i=0; i<cores; ++i) {
        const int cpu=parse<int>(list[i]);
        for (int j=0; j<i; ++j)
            if (cpu==team.cpus[j]) throw std::invalid_argument("duplicate CPU");
        if (cpu<0 || cpu>=CPU_SETSIZE) throw std::invalid_argument("invalid CPU");
        team.cpus[i]=cpu;
    }
}

inline void placement(const Team& team, bool pin)
{
    int ok=1;
    #pragma omp parallel num_threads(team.threads) reduction(&:ok)
    {
        const int cpu=team.cpus[team.rank*team.threads+omp_get_thread_num()];
        cpu_set_t mask;
        CPU_ZERO(&mask);
        CPU_SET(cpu,&mask);
        if (pin && sched_setaffinity(0,sizeof(mask),&mask)!=0) ok=0;
        ok &= omp_get_num_threads()==team.threads &&
              sched_getaffinity(0,sizeof(mask),&mask)==0 &&
              CPU_COUNT(&mask)==1 && CPU_ISSET(cpu,&mask) && sched_getcpu()==cpu;
    }
    if (!ok) throw std::runtime_error("thread or CPU assignment changed");
}
} // namespace heat2d::bench
