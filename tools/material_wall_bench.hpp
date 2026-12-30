#pragma once
#include "heat2d/mixed_mpi.hpp"
#include "mpi_affinity.hpp"
#include <array>
#include <iostream>
#include <optional>
#include <string_view>

namespace heat2d::wall_bench {
using distributed::MaterialPolicy;

inline bool selected(std::string_view name)
{
    return name=="fixed-four-reuse" || name=="fixed-four-operator"
        || name=="fixed-sixteen-reuse" || name=="fixed-sixteen-operator"
        || name=="one-compact" || name=="one-wall" || name=="four-compact"
        || name=="four-wall" || name=="four-reuse" || name=="four-wall-reuse";
}

inline MaterialPolicy policy(std::string_view name)
{
    if (name=="one-wall" || name=="four-wall") return MaterialPolicy::wall;
    if (name=="four-reuse") return MaterialPolicy::reuse;
    if (name=="four-wall-reuse") return MaterialPolicy::wall_reuse;
    return MaterialPolicy::compact;
}

// Each pass owns a fresh slab. In particular, the warmup cannot pre-populate
// either measurement. Output and cross-rank collection are outside the timer.
template<class Error>
void run(std::string_view name, distributed::World world, std::string_view layout,
         const RectilinearGrid& grid, const MaterialMap* map, const Mixed& bc, double dt,
         Field* initial, Field* ref, Field* result, Error error)
{
    const int n=grid.x.size();
    MPI_Bcast(&dt,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
    const bool study=name.substr(0,6)=="fixed-";
    if (study) name.remove_prefix(6);
    const bool immutable=study && name.substr(name.find('-')+1)=="operator";
    const int calls=name.substr(0,4)=="one-" ? 1 : name.substr(0,7)=="sixteen" ? 16 : 4;
    const auto mode=study ? MaterialPolicy::wall_reuse : policy(name);
    for (int pass=0; pass<3; ++pass) {
        const bool probe=pass==2;
        const int count=pass ? calls : 1;
        const int length=pass ? 48/count : 4;
        // Whole run, then each call (elapsed, hit, agreement, setup, compute,
        // physical rows, compute CPU, halo, reduction).
        // Two extra diagnostics for the immutable-operator study are
        // construction time and the mutable baseline's map comparison.
        constexpr int width=11;
        using Record=std::array<double,1+16*width>;
        Record local{};
        std::optional<distributed::MixedSlab> slab(std::in_place,n,n);
        std::optional<distributed::MaterialOperator> op;
        MPI_Barrier(MPI_COMM_WORLD);
        const double start=MPI_Wtime();
        slab->scatter(initial);
        for (int i=0; i<count; ++i) {
            NonuniformProfile p;
            distributed::MaterialDiagnostics d;
            const double before=MPI_Wtime();
            double build=0;
            if (immutable) {
                if (i==0) {
                    op.emplace(slab->prepare_material(dt,grid,map,bc));
                    if (probe) build=MPI_Wtime()-before;
                }
                slab->advance_material(length,*op,probe ? &p : nullptr,nullptr,probe ? &d : nullptr);
            } else {
                slab->advance_material(length,dt,grid,map,bc,probe ? &p : nullptr,mode,nullptr,
                                       probe ? &d : nullptr);
            }
            const double elapsed=MPI_Wtime()-before;
            const double fields[]={elapsed,double(d.reused),p.wait,p.setup,p.compute,
                                   d.boundary,d.cpu,p.halo,p.reduce,build,d.compare};
            static_assert(std::size(fields)==width);
            std::copy_n(fields,width,local.data()+1+width*i);
        }
        slab->gather(result);
        op.reset();
        slab.reset(); // Include releasing the retained matrix and the root key.
        local[0]=MPI_Wtime()-start;
        if (!pass) continue;
        std::array<Record,4> ranks{};
        static_assert(sizeof(Record)==sizeof(double)*std::tuple_size_v<Record>);
        MPI_Gather(local.data(),local.size(),MPI_DOUBLE,ranks.data(),local.size(),MPI_DOUBLE,0,MPI_COMM_WORLD);
        if (world.rank) continue;
        double longest=0;
        for (int rank=0; rank<4; ++rank) {
            const auto& r=ranks[rank];
            longest=std::max(longest,r[0]);
            for (int i=0; i<calls; ++i) {
                std::cout << "call," << rank << ',' << i+1 << ',' << r[0];
                for (int k=0; k<(study ? width : 9); ++k) std::cout << ',' << r[1+i*width+k];
                std::cout << '\n';
            }
        }
        std::cout << name << ',' << n << ',' << layout << ',' << calls << ',' << length << ','
                  << probe << ',' << dt << ',' << longest << ','
                  << error(result->current(),ref->current(),n*n) << ','
                  << error(result->next(),ref->next(),n*n) << '\n';
    }
}
} // namespace heat2d::wall_bench
