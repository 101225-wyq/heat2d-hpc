// One implementation per launch. Static input is resident on rank 0.
// Time all material setup and, for MPI, the two temperature transfers.
#include "heat2d/material_omp.hpp"
#include "heat2d/mixed_mpi.hpp"
#include "mpi_affinity.hpp"
#include "material_wall_bench.hpp"
#include <array>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <omp.h>
#include <string>

namespace {
using namespace heat2d;
using Clock=std::chrono::steady_clock;
using World=distributed::World;
constexpr int steps=48;

void placement(std::string_view backend, World w, char** list)
{
    if (backend=="mpi") {
        distributed::pin(w,list);
        return;
    }
    if (backend=="omp") {
        int ok=1;
        std::array<int,4> cpus{};
        for (int i=0; i<4; ++i) cpus[i]=parse<int>(list[i]);
        #pragma omp parallel reduction(&:ok)
        {
            try {
                ok&=omp_get_num_threads()==4 && distributed::current_cpu()==cpus[omp_get_thread_num()];
            } catch (...) { ok=0; }
        }
        if (!ok) throw std::runtime_error("OpenMP placement mismatch");
    } else if (distributed::current_cpu()!=parse<int>(list[0]))
        throw std::runtime_error("unexpected serial CPU");
}

double error(const double* result, const double* reference, int count)
{
    double peak=0;
    for (int p=0; p<count; ++p) {
        const double diff=std::abs(result[p]-reference[p]);
        if (!(diff<=1e-12)) throw std::runtime_error("temperature differs from serial");
        peak=std::max(peak,diff);
    }
    return peak;
}

struct Sample {
    double elapsed=0, scatter=0, gather=0;
    NonuniformProfile phase;
};

using Policy=distributed::MaterialPolicy;
Policy policy(std::string_view name)
{
    if (name=="batch") return Policy::batch;
    if (name=="compact") return Policy::compact;
    if (name=="both") return Policy::both;
    return Policy::base;
}

Sample run_mpi(std::string_view name, World world, distributed::MixedSlab& slab, const Field* initial, Field* output, int length,
               double dt, const RectilinearGrid& grid, const MaterialMap* map, const Mixed& bc, bool trace)
{
    NonuniformProfile phase;
    distributed::MaterialTrace events;
    const bool detailed=trace && name!="mpi";
    // Allocate, gather and print diagnostic records outside the solver timing.
    if (detailed) events.reserve(length);
    MPI_Barrier(MPI_COMM_WORLD);
    const double start=MPI_Wtime();
    slab.scatter(initial);
    const double input=trace ? MPI_Wtime() : 0;
    slab.advance_material(length,dt,grid,map,bc,trace ? &phase : nullptr,
                          policy(name),detailed ? &events : nullptr);
    const double solved=trace ? MPI_Wtime() : 0;
    slab.gather(output);
    const double stop=MPI_Wtime();
    // Take all phases from the rank with the longest wall time.
    const double local[]={stop-start,input-start,stop-solved,phase.setup,phase.compute,
                          phase.wait,phase.halo,phase.reduce,phase.checkpoint};
    constexpr int width=std::size(local);
    double all[4][width]{};
    MPI_Gather(local,width,MPI_DOUBLE,all,width,MPI_DOUBLE,0,MPI_COMM_WORLD);
    if (detailed) {
        static_assert(sizeof(events[0])==4*sizeof(std::int64_t));
        distributed::MaterialTrace joined(world.rank ? 0 : world.size*length);
        MPI_Gather(events.data(),4*length,MPI_INT64_T,joined.data(),4*length,MPI_INT64_T,0,MPI_COMM_WORLD);
        if (!world.rank) {
            for (int p=0; p<world.size; ++p) {
                std::cout << "rank," << p;
                for (double s : all[p]) std::cout << ',' << s;
                std::cout << '\n';
                for (int i=0; i<length; ++i) {
                    std::cout << "step," << p << ',' << i+1;
                    for (auto v : joined[p*length+i]) std::cout << ',' << v;
                    std::cout << '\n';
                }
            }
        }
    }
    const double* slow=all[0];
    for (const auto& r : all) if (r[0]>slow[0]) slow=r;
    return {slow[0],trace ? slow[1] : 0,trace ? slow[2] : 0,
            {slow[3],slow[4],slow[5],slow[6],slow[7],slow[8]}};
}

Sample run_shared(std::string_view backend, Field& output, int length, double dt,
                  const RectilinearGrid& grid, const MaterialMap& map, const Mixed& bc, bool trace)
{
    Sample sample;
    Clock::time_point ready;
    const AdvanceProbe probe{&ready,[](void* ctx) { *static_cast<Clock::time_point*>(ctx)=Clock::now(); },nullptr};
    const auto start=Clock::now();
    if (backend=="serial") advance_material(output,length,dt,grid,map,bc,trace ? &probe : nullptr);
    else if (advance_material_omp(output,length,dt,grid,map,bc,trace ? &sample.phase : nullptr)!=4)
        throw std::runtime_error("expected four OpenMP threads");
    const auto stop=Clock::now();
    sample.elapsed=std::chrono::duration<double>(stop-start).count();
    if (trace && backend=="serial") {
        sample.phase.setup=std::chrono::duration<double>(ready-start).count();
        sample.phase.compute=std::chrono::duration<double>(stop-ready).count();
    }
    return sample;
}

void sample(std::string_view backend, const std::string& dir, World w, int n, std::string_view layout)
{
    if ((n!=64 && n!=256 && n!=1024) || (layout!="aligned" && layout!="crossing"))
        throw std::invalid_argument("invalid size or material layout");
    const RectilinearGrid g{Axis::stretched(n-1,1,.6),Axis::stretched(n-1,1,-.4)};
    const Mixed bc{Dirichlet{25},Convection{3,15},NormalGradient{.25},Convection{2,10}};
    std::optional<Field> initial, ref, result;
    MaterialMap map;
    double dt=0;
    if (!w.rank) {
        initial.emplace(n,n);
        map.reserve(n*n);
        for (int j=0; j<n; ++j) {
            for (int i=0; i<n; ++i) {
                const bool high=(layout=="aligned" ? j : i)>=n/2;
                map.push_back(high ? Material{8,3,-5} : Material{1,2,12});
                initial->exchange_data()[j*n+i]=20+30*g.x.node(i)*(1-g.y.node(j));
            }
        }
        const std::string path=dir+"/"+std::to_string(n)+"-"+std::string(layout)+".bin";
        const auto bytes=sizeof(double)*n*n;
        if (backend=="ref") {
            dt=.8*material_dt_limit(g,map,bc);
            advance_material(*initial,steps,dt,g,map,bc);
            std::ofstream out(path,std::ios::binary);
            out.write(reinterpret_cast<const char*>(&dt),sizeof(dt));
            for (const auto* f : {initial->current(),static_cast<const double*>(initial->next())})
                out.write(reinterpret_cast<const char*>(f),bytes);
            out.close();
            if (!out) throw std::runtime_error("failed to write serial reference");
            return;
        }
        ref.emplace(n,n);
        result.emplace(n,n);
        std::ifstream in(path,std::ios::binary);
        in.read(reinterpret_cast<char*>(&dt),sizeof(dt));
        for (double* f : {ref->exchange_data(),ref->next()}) in.read(reinterpret_cast<char*>(f),bytes);
        if (!in || in.peek()!=EOF) throw std::runtime_error("invalid serial reference");
    }
    if (wall_bench::selected(backend)) {
        wall_bench::run(backend,w,layout,g,w.rank ? nullptr : &map,bc,dt,w.rank ? nullptr : &*initial,
                        w.rank ? nullptr : &*ref,w.rank ? nullptr : &*result,error);
        return;
    }
    std::optional<distributed::MixedSlab> slab;
    if (w.size>1) {
        MPI_Bcast(&dt,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
        slab.emplace(n,n);
    }
    // Uninstrumented measurement first, a separate diagnostic pass second.
    for (int r=0; r<3; ++r) {
        const int length=r ? steps : 4;
        const bool trace=r==2;
        Sample v;
        if (slab) {
            v=run_mpi(backend,w,*slab,w.rank ? nullptr : &*initial,w.rank ? nullptr : &*result,
                      length,dt,g,w.rank ? nullptr : &map,bc,trace);
        } else {
            *result=*initial;
            v=run_shared(backend,*result,length,dt,g,map,bc,trace);
        }
        if (r && !w.rank) {
            const auto& p=v.phase;
            std::cout << backend << ',' << n << ',' << layout << ',' << steps << ',' << dt << ','
                      << trace << ',' << v.elapsed << ',' << v.scatter << ',' << p.wait << ','
                      << p.setup << ',' << p.compute << ',' << p.halo << ',' << p.reduce << ','
                      << v.gather << ',' << error(result->current(),ref->current(),n*n) << ','
                      << error(result->next(),ref->next(),n*n) << '\n';
        }
    }
}
} // namespace

int main(int argc,char** argv)
{
    if (argc<8) return 1;
    const std::string_view backend=argv[1];
    const bool study=backend=="base" || backend=="batch" || backend=="compact" || backend=="both";
    const bool mpi=backend=="mpi" || study || wall_bench::selected(backend);
    World w{0,1};
    if (mpi) {
        MPI_Init(&argc,&argv);
        MPI_Comm_rank(MPI_COMM_WORLD,&w.rank);
        MPI_Comm_size(MPI_COMM_WORLD,&w.size);
    }
    try {
        if (backend!="ref" && backend!="serial" && backend!="omp" && !(mpi && w.size==4))
            throw std::invalid_argument("expected ref, serial, omp or four MPI ranks");
        std::cout << std::setprecision(17);
        if (study) {
            MPI_Comm local;
            MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,&local);
            int peers=0;
            MPI_Comm_size(local,&peers);
            MPI_Comm_free(&local);
            if (peers!=4) throw std::invalid_argument("step timestamps require a shared Linux host");
        }
        placement(mpi ? "mpi" : backend,w,argv+3);
        for (int i=7; i<argc; ++i) {
            const std::string_view spec=argv[i];
            const auto split=spec.find(':');
            if (split==spec.npos) throw std::invalid_argument("expected N:layout");
            sample(backend,argv[2],w,parse<int>(spec.substr(0,split)),spec.substr(split+1));
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        if (mpi) MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    if (mpi) MPI_Finalize();
}
