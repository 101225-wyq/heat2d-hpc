#pragma once
#include "../src/mpi_domain.hpp"
#include "team_counters.hpp"
#include <algorithm>
#include <array>
#include <sched.h>
#include <thread>

namespace heat2d::distributed {
// The placement experiment reuses the same MPI processes, OpenMP threads
// and fields. Only the OS CPU of each thread changes between solves.
using Placement = std::array<int,8>;

inline Placement mapped(const Placement& base, char code)
{
    Placement cpus{};
    for (int rank=0; rank<4; ++rank) {
        // A-D rotate pairs, E-H also reverse both roles in every pair.
        // I/J leave ranks in place and reverse only even/odd ranks.
        const int offset = code<'I' ? (code-'A')%4 : 0;
        const bool flip = code<'I' ? code>='E' : rank%2==code-'I';
        for (int tid=0; tid<2; ++tid)
            cpus[2*rank+tid] = base[2*((rank+offset)%4)+(tid^int(flip))];
    }
    return cpus;
}

inline Placement placement(World w, const TeamCounters& pmu, const Placement* requested = nullptr)
{
    std::array<int,2> local{-1,-1};
    #pragma omp parallel num_threads(2) default(none) shared(local,pmu) firstprivate(w,requested)
    {
        const int tid = omp_get_thread_num();
        cpu_set_t mask;
        CPU_ZERO(&mask);
        bool ok = pmu.owner(tid)==std::this_thread::get_id();
        if (requested) {
            CPU_SET((*requested)[2*w.rank+tid],&mask);
            ok = ok && sched_setaffinity(0,sizeof(mask),&mask)==0;
        }
        const int cpu = sched_getcpu();
        if (ok && cpu>=0 && cpu<CPU_SETSIZE &&
            sched_getaffinity(0,sizeof(mask),&mask)==0 && CPU_COUNT(&mask)==1 && CPU_ISSET(cpu,&mask))
            local[tid] = cpu;
    }
    Placement actual{};
    MPI_Allgather(local.data(),2,MPI_INT,actual.data(),2,MPI_INT,MPI_COMM_WORLD);
    auto sorted = actual;
    std::sort(sorted.begin(),sorted.end());
    if (sorted.front()<0 || std::adjacent_find(sorted.begin(),sorted.end())!=sorted.end() ||
        (requested && actual!=*requested))
        throw std::runtime_error("placement requires eight distinct CPUs and verified singleton masks");
    return actual;
}
} // namespace heat2d::distributed
