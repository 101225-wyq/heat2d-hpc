#pragma once
#include "../src/mpi_domain.hpp"
#include "heat2d/case.hpp"
#include <algorithm>
#include <sched.h>
#include <vector>

namespace heat2d::distributed {
inline int current_cpu()
{
    cpu_set_t mask;
    const int cpu = sched_getcpu();
    if (cpu < 0 || cpu >= CPU_SETSIZE || sched_getaffinity(0, sizeof(mask), &mask) != 0 ||
        CPU_COUNT(&mask) != 1 || !CPU_ISSET(cpu, &mask))
        throw std::runtime_error("rank is not pinned");
    return cpu;
}

inline int pin(World w, char** list)
{
    std::vector<int> cpus;
    for (int i = 0; i < w.size; ++i) {
        const int cpu = parse<int>(list[i]);
        if (cpu < 0 || cpu >= CPU_SETSIZE || std::find(cpus.begin(), cpus.end(), cpu) != cpus.end())
            throw std::invalid_argument("expected distinct CPU numbers");
        cpus.push_back(cpu);
    }
    cpu_set_t mask;
    CPU_ZERO(&mask);
    CPU_SET(cpus[w.rank], &mask);
    if (sched_setaffinity(0, sizeof(mask), &mask) != 0 || current_cpu() != cpus[w.rank])
        throw std::runtime_error("cannot pin MPI worker");
    return cpus[w.rank];
}
}
