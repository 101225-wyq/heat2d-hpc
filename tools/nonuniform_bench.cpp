// Process placement is verified here, launch order is balanced in Python.
#include "mixed_cases.hpp"
#include "heat2d/mixed_mpi.hpp"
#include "heat2d/nonuniform_omp.hpp"
#ifdef HEAT2D_NONUNIFORM_HYBRID
#include "heat2d/nonuniform_hybrid.hpp"
#include "../src/mpi_thread.hpp"
#endif
#include <mpi.h>
#include <omp.h>
#include <sched.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iostream>
#include <optional>
#include <string>

namespace {
using namespace heat2d;
constexpr int steps=96;
using Clock=std::chrono::steady_clock;

int team_size(std::string_view backend)
{
#ifdef HEAT2D_NONUNIFORM_HYBRID
    if (backend=="h14") return 4;
    if (backend=="h22") return 2;
    if (backend=="h41") return 1;
#else
    (void)backend;
#endif
    return 0;
}

bool pinned(int cpu)
{
    cpu_set_t set;
    CPU_ZERO(&set);
    return !sched_getaffinity(0,sizeof(set),&set) && CPU_COUNT(&set)==1 && CPU_ISSET(cpu,&set);
}

bool bind_cpu(int cpu)
{
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(cpu,&set);
    return !sched_setaffinity(0,sizeof(set),&set) && pinned(cpu);
}

void placement(std::string_view backend, int rank, const std::array<int,4>& cpus)
{
    int ok=1;
    const int threads=team_size(backend);
    if (threads) {
        #pragma omp parallel num_threads(threads) reduction(&:ok)
        ok&=omp_get_num_threads()==threads && bind_cpu(cpus[rank*threads+omp_get_thread_num()]);
    } else if (backend=="omp") {
        #pragma omp parallel reduction(&:ok)
        ok&=omp_get_num_threads()==4 && pinned(cpus[omp_get_thread_num()]);
    } else {
        ok=backend=="mpi" ? bind_cpu(cpus[rank]) : pinned(cpus[rank]);
    }
    if (!ok) throw std::runtime_error("unexpected CPU placement");
}

double error(const double* u, const double* expected, int count)
{
    double worst=0;
    for (int p=0; p<count; ++p) {
        const double d=std::abs(u[p]-expected[p]);
        if (!(d<=1e-12)) throw std::runtime_error("field differs from baseline serial");
        worst=std::max(worst,d);
    }
    return worst;
}

void sample(std::string_view backend, const std::string& dir, int rank, int n)
{
    if (n!=64 && n!=256 && n!=1024) throw std::invalid_argument("unexpected grid size");
    const int threads=team_size(backend);
    const bool mpi=backend=="mpi" || threads;
    const auto bc=bench::walls("DRNR");
    const RectilinearGrid grid{Axis::stretched(n,1,0.6),Axis::stretched(n,1,-0.4)};
    const double dt=0.8*nonuniform_dt_limit(grid,1,1,bc);
    const int cols=n+1, count=cols*cols;
    const auto path=dir+"/"+std::to_string(n)+".bin";
    std::optional<Field> initial, output, ref;
    if (rank==0) {
        initial.emplace(cols,cols);
        for (int j=0; j<cols; ++j)
            for (int i=0; i<cols; ++i)
                initial->exchange_data()[j*cols+i]=20+40*std::sin(pi*grid.x.node(i))*std::sin(pi*grid.y.node(j));
        const auto bytes=sizeof(double)*count;
        if (backend=="ref") {
            advance_nonuniform(*initial,steps,1,1,dt,grid,bc);
            std::ofstream save(path,std::ios::binary);
            for (auto data : {initial->current(),static_cast<const double*>(initial->next())})
                save.write(reinterpret_cast<const char*>(data),bytes);
            save.close();
            if (!save) throw std::runtime_error("cannot save reference");
            return;
        }
        ref.emplace(cols,cols);
        std::ifstream read(path,std::ios::binary);
        for (auto data : {ref->exchange_data(),ref->next()})
            read.read(reinterpret_cast<char*>(data),bytes);
        if (!read || read.peek()!=EOF) throw std::runtime_error("invalid reference");
        output=*initial;
    }
    std::optional<distributed::MixedSlab> slab;
    if (mpi) slab.emplace(cols,cols);
    for (int r=0; r<=4; ++r) {
        const int length=r==0 ? 8 : steps;
        const bool trace=r==4;
        NonuniformProfile phases;
        auto* profile=trace ? &phases : nullptr;
        double seconds=0, transfer[2]={};
#ifdef HEAT2D_NONUNIFORM_HYBRID
        distributed::NonuniformHybridProfile team;
#endif
        if (mpi) {
            if (trace) MPI_Barrier(MPI_COMM_WORLD);
            const double t=trace ? MPI_Wtime() : 0;
            slab->scatter(initial ? &*initial : nullptr);
            if (trace) transfer[0]=MPI_Wtime()-t;
            MPI_Barrier(MPI_COMM_WORLD);
            const double start=MPI_Wtime();
#ifdef HEAT2D_NONUNIFORM_HYBRID
            if (threads)
                distributed::advance_nonuniform_hybrid(*slab,length,1,1,dt,grid,bc,threads,trace ? &team : nullptr);
            else
#endif
                slab->advance_nonuniform(length,1,1,dt,grid,bc,profile);
            seconds=MPI_Wtime()-start;
            // All reported inner phases belong to the slowest rank of this run.
#ifdef HEAT2D_NONUNIFORM_HYBRID
            if (threads) phases=team.primary;
#endif
            double local[]={seconds,phases.setup,phases.compute,phases.wait,phases.halo,
                            phases.reduce,phases.checkpoint,
#ifdef HEAT2D_NONUNIFORM_HYBRID
                            team.barrier,team.team_compute,team.team_wait,
#endif
            };
            constexpr int width=std::size(local);
            double times[4][width]{};
            MPI_Gather(local,width,MPI_DOUBLE,times,width,MPI_DOUBLE,0,MPI_COMM_WORLD);
            if (trace) MPI_Barrier(MPI_COMM_WORLD);
            const double end=trace ? MPI_Wtime() : 0;
            slab->gather(output ? &*output : nullptr);
            if (trace) {
                transfer[1]=MPI_Wtime()-end;
                MPI_Allreduce(MPI_IN_PLACE,transfer,2,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
            }
            if (rank==0) {
                const double* slow=times[0];
                for (const auto& row : times) if (row[0]>slow[0]) slow=row;
                seconds=slow[0];
                phases={slow[1],slow[2],slow[3],slow[4],slow[5],slow[6]};
#ifdef HEAT2D_NONUNIFORM_HYBRID
                team.barrier=slow[7];
                team.team_compute=slow[8];
                team.team_wait=slow[9];
#endif
            }
        } else {
            *output=*initial;
            const auto start=Clock::now();
            if (backend=="serial") advance_nonuniform(*output,length,1,1,dt,grid,bc,profile);
            else if (advance_nonuniform_omp(*output,length,1,1,dt,grid,bc,profile)!=4)
                throw std::runtime_error("wrong thread count");
            seconds=std::chrono::duration<double>(Clock::now()-start).count();
        }
        if (rank==0 && r>0) {
            const double now=error(output->current(),ref->current(),count);
            const double prev=error(output->next(),ref->next(),count);
            std::cout << (trace ? 1 : r) << ',' << trace << ',' << backend << ',' << n << ','
                      << steps << ',' << seconds << ',' << phases.setup << ',' << phases.compute
#ifdef HEAT2D_NONUNIFORM_HYBRID
                      << ',' << (mpi ? phases.wait : 0) << ',' << (mpi ? team.barrier : phases.wait)
                      << ',' << phases.halo << ',' << phases.reduce << ',' << transfer[0] << ',' << transfer[1]
                      << ',' << team.team_compute << ',' << team.team_wait
#else
                      << ',' << phases.wait << ',' << phases.halo << ',' << phases.reduce << ','
                      << phases.checkpoint << ',' << transfer[0] << ',' << transfer[1]
#endif
                      << ',' << now << ',' << prev << '\n';
        }
    }
}
} // namespace

int main(int argc,char** argv)
{
    if (argc<8) return 1;
    const std::string_view backend=argv[1];
    const int threads=team_size(backend);
    const bool mpi=backend=="mpi" || threads;
    int rank=0, workers=1;
    if (mpi) {
#ifdef HEAT2D_NONUNIFORM_HYBRID
        if (threads) {
            if (!heat2d::distributed::init_funneled(&argc,&argv)) return 1;
        } else
#endif
            MPI_Init(&argc,&argv);
        MPI_Comm_rank(MPI_COMM_WORLD,&rank);
        MPI_Comm_size(MPI_COMM_WORLD,&workers);
    }
    try {
        if (!(backend=="ref" || backend=="serial" || backend=="omp"
              || (mpi && workers==(threads ? 4/threads : 4))))
            throw std::invalid_argument("unknown backend or expected four parallel workers");
        std::array<int,4> cpus{};
        for (int i=0; i<4; ++i) {
            cpus[i]=heat2d::parse<int>(argv[i+3]);
            if (cpus[i]<0 || cpus[i]>=CPU_SETSIZE) throw std::invalid_argument("invalid CPU");
        }
        std::cout << std::setprecision(17);
        for (int i=7; i<argc; ++i) {
            placement(backend,rank,cpus);
            sample(backend,argv[2],rank,heat2d::parse<int>(argv[i]));
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        if (mpi) MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    if (mpi) MPI_Finalize();
}
