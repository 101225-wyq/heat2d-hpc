// One backend per process launch. Python balances launch and layout order.
#include "mixed_cases.hpp"
#include "heat2d/mixed_mpi.hpp"
#include "heat2d/mixed_omp.hpp"
#include <mpi.h>
#include <omp.h>
#include <sched.h>
#include <array>
#include <chrono>
#include <iostream>
#include <optional>
#include <string_view>

namespace {
using namespace heat2d;
constexpr int steps=96;
using Clock=std::chrono::steady_clock;

bool pinned(int cpu)
{
    cpu_set_t set;
    CPU_ZERO(&set);
    return sched_getaffinity(0,sizeof(set),&set)==0 && CPU_COUNT(&set)==1 && CPU_ISSET(cpu,&set);
}

void check_placement(std::string_view name, int rank, int workers, const std::array<int,4>& cpus)
{
    int ok=1;
    if (name=="openmp") {
        #pragma omp parallel reduction(&:ok)
        {
            ok &= omp_get_num_threads()==workers && pinned(cpus[omp_get_thread_num()]);
        }
    } else {
        ok = pinned(cpus[rank]);
    }
    if (!ok) throw std::runtime_error("unexpected worker count or CPU placement");
}

void sample(std::string_view name, int rank, int workers, int n, std::string_view label)
{
    if (n!=256 && n!=1024) throw std::invalid_argument("invalid benchmark size");
    const Mixed bc=bench::walls(label);
    const double dx=1.0/n, dt=dx*dx/8;
    std::optional<Field> initial, result;
    if (rank==0) {
        initial.emplace(bench::initial(n));
        result=*initial;
    }
    double seconds=0;
    if (name=="mpi") {
        distributed::MixedSlab slab(n+1,n+1);
        slab.scatter(rank==0 ? &*initial : nullptr);
        slab.advance(8,1,1,dt,dx,dx,bc);
        slab.scatter(rank==0 ? &*initial : nullptr);
        MPI_Barrier(MPI_COMM_WORLD);
        const double start=MPI_Wtime();
        slab.advance(steps,1,1,dt,dx,dx,bc);
        const double elapsed=MPI_Wtime()-start;
        MPI_Reduce(&elapsed,&seconds,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
        slab.gather(rank==0 ? &*result : nullptr);
    } else {
        const auto advance=[&](int count) {
            if (name=="serial") advance_mixed(*result,count,1,1,dt,dx,dx,bc);
            else if (advance_mixed_omp(*result,count,1,1,dt,dx,dx,bc)!=workers)
                throw std::runtime_error("wrong OpenMP team size");
        };
        advance(8);
        *result=*initial;
        const auto start=Clock::now();
        advance(steps);
        seconds=std::chrono::duration<double>(Clock::now()-start).count();
    }
    if (rank==0) {
        advance_mixed(*initial,steps,1,1,dt,dx,dx,bc);
        const double current=max_difference(*result,*initial);
        initial->swap_buffers();
        result->swap_buffers();
        const double previous=max_difference(*result,*initial);
        if (!(current<=1e-12 && previous<=1e-12 && seconds>0 && std::isfinite(seconds)))
            throw std::runtime_error("invalid mixed timing or two-layer comparison");
        std::cout << std::setprecision(17) << name << ',' << workers << ',' << n << ','
                  << steps << ',' << label << ',' << seconds << ',' << current << ',' << previous << '\n';
    }
}
} // namespace

int main(int argc, char** argv)
{
    if (argc<7) return 1;
    const std::string_view name=argv[1];
    const bool mpi=name=="mpi";
    int rank=0, workers=1;
    if (mpi) {
        MPI_Init(&argc,&argv);
        MPI_Comm_rank(MPI_COMM_WORLD,&rank);
        MPI_Comm_size(MPI_COMM_WORLD,&workers);
    }
    try {
        if (name=="openmp") workers=4;
        else if (name!="serial" && !(mpi && workers==4))
            throw std::invalid_argument("expected serial, openmp or mpi with four ranks");
        std::array<int,4> cpus{};
        for (int i=0; i<4; ++i) {
            cpus[i]=parse<int>(argv[i+2]);
            if (cpus[i]<0 || cpus[i]>=CPU_SETSIZE) throw std::invalid_argument("invalid CPU");
        }
        if (mpi) {
            cpu_set_t set;
            CPU_ZERO(&set);
            CPU_SET(cpus[rank],&set);
            if (sched_setaffinity(0,sizeof(set),&set)) throw std::runtime_error("cannot pin rank");
        }
        for (int i=6; i<argc; ++i) {
            const std::string_view spec=argv[i];
            const auto pos=spec.find(':');
            if (pos==spec.npos) throw std::invalid_argument("expected N:layout");
            check_placement(name,rank,workers,cpus);
            sample(name,rank,workers,parse<int>(spec.substr(0,pos)),spec.substr(pos+1));
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        if (mpi) MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    if (mpi) MPI_Finalize();
}
