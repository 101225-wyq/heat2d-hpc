#include "heat2d/nonuniform_omp.hpp"
#include "nonuniform_step.hpp"
#include <atomic>
#include <omp.h>
#include <stdexcept>
#include <utility>

namespace heat2d {
namespace {
template<bool trace>
int run(Field& field, int steps, double alpha, double k, double dt,
        const RectilinearGrid& grid, const Mixed& bc, NonuniformProfile* profile)
{
    double start=0;
    if constexpr (trace) start=omp_get_wtime();
    const int cols=field.cols(), rows=field.rows();
    const detail::NonuniformStep kernel(cols,rows,steps,alpha,k,dt,grid,bc);
    double* old=field.exchange_data();
    double* next=field.next();
    kernel.project(old,0,rows);
    double work=0, waiting=0;
    if constexpr (trace) {
        *profile={};
        profile->setup=omp_get_wtime()-start;
    }
    int threads=0;
    std::atomic<int> failed_step{steps};
    #pragma omp parallel default(none) shared(kernel,threads,failed_step,work,waiting) firstprivate(old,next,steps,cols,rows)
    {
        double local_work=0, local_wait=0;
        #pragma omp master
        threads=omp_get_num_threads();
        for (int step=0; step<steps; ++step) {
            double begin=0, arrived=0;
            if constexpr (trace) begin=omp_get_wtime();
            #pragma omp for schedule(static) nowait
            for (int j=0; j<rows; ++j) {
                const auto offset=static_cast<std::size_t>(j)*cols;
                if (!kernel.row(old+offset,next+offset,j)) failed_step=step;
            }
            if constexpr (trace) arrived=omp_get_wtime();
            #pragma omp barrier
            if constexpr (trace) {
                local_wait+=omp_get_wtime()-arrived;
                local_work+=arrived-begin;
            }
            // A faster worker may already report a failure in the NEXT step.
            if (failed_step==step) break;
            // The loop barrier completes all writes. Each thread swaps its
            // private pointers, including threads that received no rows.
            std::swap(old,next);
        }
        if constexpr (trace) {
            #pragma omp atomic update
            work+=local_work;
            #pragma omp atomic update
            waiting+=local_wait;
        }
    }
    if (failed_step%2) field.swap_buffers();
    if (failed_step<steps) throw std::overflow_error("non-finite or out-of-range temperature");
    if constexpr (trace) {
        profile->compute=work/threads;
        profile->wait=waiting/threads;
    }
    return threads;
}
} // namespace

int advance_nonuniform_omp(Field& field, int steps, double alpha, double k, double dt,
                           const RectilinearGrid& grid, const Mixed& bc,
                           NonuniformProfile* profile)
{
    auto solve=profile ? run<true> : run<false>;
    return solve(field,steps,alpha,k,dt,grid,bc,profile);
}
} // namespace heat2d
