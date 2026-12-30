#include "heat2d/nonuniform_hybrid.hpp"
#include "mixed_slab.hpp"
#include "mpi_domain.hpp"
#include "nonuniform_step.hpp"
#include <atomic>
#include <omp.h>

namespace heat2d::distributed {
namespace {
void check_team(int& invalid)
{
    MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
}

void check_step(int& ok)
{
    MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
}

template<bool trace>
void run(MixedSlab& slab, int steps, double alpha, double k, double dt,
         const RectilinearGrid& grid, const Mixed& bc, int threads, NonuniformHybridProfile* profile)
{
    double begin=0, ready=0;
    if constexpr (trace) begin=omp_get_wtime();
    const auto s=SlabAccess::nonuniform(slab,steps,alpha,k,dt,grid,bc,threads,-2);
    if (threads<1) throw std::invalid_argument("expected positive thread count");
    int provided=0;
    MPI_Query_thread(&provided);
    int invalid=provided<MPI_THREAD_FUNNELED || threads>omp_get_thread_limit();
    check_team(invalid);
    if (invalid) throw std::invalid_argument("unsupported MPI thread level or OpenMP team size");
    if constexpr (trace) {
        *profile={};
        ready=omp_get_wtime();
        profile->primary.wait=ready-begin;
    }
    const detail::NonuniformStep kernel(s.cols,s.rows,steps,alpha,k,dt,grid,bc);
    std::atomic<bool> overflow{false};
    int ok=1;
    const auto halo=[&]() {
        if (s.ranks==1) return;
        double start=0;
        if constexpr (trace) start=omp_get_wtime();
        exchange(s.local,s.part);
        if constexpr (trace) profile->primary.halo+=omp_get_wtime()-start;
    };
    // Only the initial thread calls MPI. Publish the old layer and its halos
    // together so the next iteration needs no separate receive barrier.
    #pragma omp parallel num_threads(threads) default(none) shared(s,kernel,halo,invalid,overflow,ok,profile,ready,steps,threads)
    {
#ifdef HEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS
        const bool synchronize=threads>1;
#else
        constexpr bool synchronize=true;
#endif
        double work=0, waiting=0;
        #pragma omp master
        {
            invalid=omp_get_num_threads()!=threads;
            check_team(invalid);
            if (!invalid) kernel.project(s.local.exchange_data()+s.cols,s.first,s.part.owned);
            if constexpr (trace) profile->primary.setup=omp_get_wtime()-ready;
            if (!invalid && steps) halo();
        }
        #pragma omp barrier
        if (!invalid) {
            for (int t=0; t<steps; ++t) {
                double start=0, arrived=0;
                if constexpr (trace) start=omp_get_wtime();
                #pragma omp for schedule(static) nowait
                for (int j=0; j<s.part.owned; ++j) {
                    const auto offset=static_cast<std::size_t>(j+1)*s.cols;
                    if (!kernel.row(s.local.current()+offset,s.local.next()+offset,s.first+j))
                        overflow.store(true,std::memory_order_relaxed);
                }
                if constexpr (trace) {
                    arrived=omp_get_wtime();
                    work+=arrived-start;
                }
                // A team of one has no peer writes to wait for.
                if (synchronize) {
                    #pragma omp barrier
                    if constexpr (trace) waiting+=omp_get_wtime()-arrived;
                }
                #pragma omp master
                {
                    ok=!overflow.load(std::memory_order_relaxed);
                    if (s.ranks>1) {
                        if constexpr (trace) start=omp_get_wtime();
                        check_step(ok);
                        if constexpr (trace) profile->primary.reduce+=omp_get_wtime()-start;
                    }
                    if (ok) {
                        s.local.swap_buffers();
                        if (t+1<steps) halo();
                    }
                }
                if (synchronize) {
                    if constexpr (trace) arrived=omp_get_wtime();
                    #pragma omp barrier
                    if constexpr (trace) waiting+=omp_get_wtime()-arrived;
                }
                if (!ok) break;
            }
        }
        if constexpr (trace) {
            #pragma omp master
            {
                profile->primary.compute=work;
                profile->barrier=waiting;
            }
            #pragma omp atomic update
            profile->team_compute+=work/threads;
            #pragma omp atomic update
            profile->team_wait+=waiting/threads;
        }
    }
    if (invalid) throw std::invalid_argument("runtime changed requested OpenMP team size");
    if (!ok) throw std::overflow_error("non-finite or out-of-range temperature");
}
} // namespace

void advance_nonuniform_hybrid(MixedSlab& slab, int steps, double alpha, double k, double dt,
                               const RectilinearGrid& grid, const Mixed& bc, int threads,
                               NonuniformHybridProfile* profile)
{
    if (omp_get_level()!=0) throw std::logic_error("call hybrid solver outside an OpenMP team");
    auto solve=profile ? run<true> : run<false>;
    solve(slab,steps,alpha,k,dt,grid,bc,threads,profile);
}
} // namespace heat2d::distributed
