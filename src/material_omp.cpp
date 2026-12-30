#include "heat2d/material_omp.hpp"
#include "material_step.hpp"
#include <atomic>
#include <cmath>
#include <exception>
#include <omp.h>
#include <stdexcept>
#include <utility>

namespace heat2d {
namespace {
template<bool measure>
int run(Field& field, int steps, double dt, const RectilinearGrid& grid,
        const MaterialMap& map, const Mixed& bc, NonuniformProfile* profile)
{
    const double start=measure ? omp_get_wtime() : 0;
    const int height=field.rows();
    const auto cols=static_cast<std::size_t>(field.cols());
    // Check every k before any thread uses a neighbour's material.
    detail::validate_materials(grid,map);
    if (field.cols()!=grid.x.size() || height!=grid.y.size() ||
        steps<0 || !(dt>0 && std::isfinite(dt)))
        throw std::invalid_argument("invalid material dimensions, steps or dt");
    std::vector<detail::MaterialRow> rows(height);
    auto* old=field.exchange_data();
    auto* next=field.next();
    int team=0;
    std::exception_ptr failure;
    std::atomic<int> failed_step{steps};
    double work=0, wait=0;
    #pragma omp parallel default(none) shared(map,grid,bc,rows,team,failure,failed_step,profile) \
        firstprivate(height,cols,old,next,dt,steps,start) reduction(+:work,wait)
    {
        #pragma omp master
        team=omp_get_num_threads();
        // Same row ownership for first touch, projection and each sweep.
        // Never let an exception escape a work-sharing region.
        #pragma omp for schedule(static)
        for (int j=0; j<height; ++j) {
            try {
                const auto* m=map.data()+j*cols;
                rows[j].prepare(grid,bc,j,m,dt);
            } catch (...) {
                #pragma omp critical(heat2d_material_setup)
                {
                    if (!failure) failure=std::current_exception();
                }
            }
        }
        if (!failure) {
            #pragma omp for schedule(static)
            for (int j=0; j<height; ++j) rows[j].project(old+j*cols);
            if constexpr (measure) {
                #pragma omp single
                {
                    *profile={};
                    profile->setup=omp_get_wtime()-start;
                }
            }
            for (int t=0; t<steps; ++t) {
                const double begin=measure ? omp_get_wtime() : 0;
                #pragma omp for schedule(static) nowait
                for (int j=0; j<height; ++j)
                    if (!rows[j].update(old+j*cols,next+j*cols)) failed_step=t;
                const double arrived=measure ? omp_get_wtime() : 0;
                #pragma omp barrier
                if constexpr (measure) {
                    wait+=omp_get_wtime()-arrived;
                    work+=arrived-begin;
                }
                // A faster thread can already be on t+1. Stop at its epoch.
                if (failed_step==t) break;
                std::swap(old,next);
            }
        }
    }
    if (failure) std::rethrow_exception(failure);
    if (failed_step%2) field.swap_buffers();
    if (failed_step<steps) throw std::overflow_error("non-finite or out-of-range temperature");
    if constexpr (measure) {
        profile->compute=work/team;
        profile->wait=wait/team;
    }
    return team;
}
} // namespace

int advance_material_omp(Field& field, int steps, double dt, const RectilinearGrid& grid,
                         const MaterialMap& map, const Mixed& bc, NonuniformProfile* profile)
{
    const auto solve=profile ? run<true> : run<false>;
    return solve(field,steps,dt,grid,map,bc,profile);
}
} // namespace heat2d
