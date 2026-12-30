// Off-clock audit on the actual benchmark meshes. No PMPI wrappers in timers.
#include "../tools/mixed_cases.hpp"
#include "nonuniform_heat.hpp"
#include "heat2d/mixed_mpi.hpp"
#ifdef HEAT2D_NONUNIFORM_HYBRID
#include "heat2d/nonuniform_hybrid.hpp"
#include <omp.h>
#else
#include "heat2d/nonuniform_omp.hpp"
#endif
#include <cstdlib>
#include <thread>
#include <mpi.h>
#include <iomanip>
#include <iostream>
#include <optional>

namespace {
int sends=0, guards=0, rank=0, ranks=0;
std::thread::id init_thread;

// Under FUNNELED a bad caller may not even call MPI to report the error.
void require_init_thread()
{
    if (std::this_thread::get_id()!=init_thread) {
        std::cerr << "MPI call outside the initializing thread\n";
        std::abort();
    }
}
}

extern "C" int MPI_Query_thread(int* provided)
{
    require_init_thread();
    return PMPI_Query_thread(provided);
}

extern "C" int MPI_Bcast(void* buffer, int count, MPI_Datatype datatype, int root, MPI_Comm comm)
{
    require_init_thread();
    return PMPI_Bcast(buffer,count,datatype,root,comm);
}

extern "C" int MPI_Sendrecv(const void* send, int sc, MPI_Datatype st, int dest, int stag,
                            void* recv, int rc, MPI_Datatype rt, int source, int rtag,
                            MPI_Comm comm, MPI_Status* status)
{
    require_init_thread();
    ++sends;
    return PMPI_Sendrecv(send,sc,st,dest,stag,recv,rc,rt,source,rtag,comm,status);
}

extern "C" int MPI_Allreduce(const void* send, void* recv, int n, MPI_Datatype type,
                             MPI_Op op, MPI_Comm comm)
{
    require_init_thread();
    if (op==MPI_MIN && n==1 && type==MPI_INT) ++guards;
    return PMPI_Allreduce(send,recv,n,type,op,comm);
}

namespace {
using namespace heat2d;
constexpr int steps=96;

void compare(const Field& ref, const Field& result, double& now, double& prev)
{
    for (int p=0; p<ref.cols()*ref.rows(); ++p) {
        const double a=std::abs(ref.current()[p]-result.current()[p]);
        const double b=std::abs(ref.next()[p]-result.next()[p]);
        CHECK(a<=1e-12 && b<=1e-12);
        now=std::max(now,a);
        prev=std::max(prev,b);
    }
}

void check(int n)
{
    CHECK(n==64 || n==256 || n==1024);
    const auto bc=bench::walls("DRNR");
    const RectilinearGrid grid{Axis::stretched(n,1,0.6),Axis::stretched(n,1,-0.4)};
    const double dt=0.8*nonuniform_dt_limit(grid,1,1,bc);
    std::optional<Field> serial, gathered;
#ifndef HEAT2D_NONUNIFORM_HYBRID
    std::optional<Field> omp;
#endif
    if (rank==0) {
        serial.emplace(n+1,n+1);
        for (int j=0; j<=n; ++j)
            for (int i=0; i<=n; ++i)
                serial->exchange_data()[j*(n+1)+i]=20+40*std::sin(pi*grid.x.node(i))*std::sin(pi*grid.y.node(j));
#ifndef HEAT2D_NONUNIFORM_HYBRID
        omp=serial;
#endif
        gathered=serial;
    }
    distributed::MixedSlab one(n+1,n+1), whole(n+1,n+1);
    one.scatter(serial ? &*serial : nullptr);
    whole.scatter(serial ? &*serial : nullptr);
    double now=0,prev=0;
    audit::HeatAudit q(grid,1,1,bc,ranks);
    const auto advance=[&](distributed::MixedSlab& slab, int count) {
#ifdef HEAT2D_NONUNIFORM_HYBRID
        // Audit the profiled one-step path and the uninstrumented 96-step path.
        distributed::NonuniformHybridProfile profile;
        distributed::advance_nonuniform_hybrid(slab,count,1,1,dt,grid,bc,omp_get_max_threads(),
                                                count==1 ? &profile : nullptr);
        if (count==1) {
            const auto& p=profile.primary;
            for (double time : {p.wait,p.setup,p.compute,p.halo,p.reduce,profile.barrier,
                                profile.team_compute,profile.team_wait})
                CHECK(std::isfinite(time) && time>=0);
            if (ranks==1) CHECK(p.halo==0 && p.reduce==0);
#ifdef HEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS
            if (omp_get_max_threads()==1) CHECK(profile.barrier==0 && profile.team_wait==0);
#endif
        }
#else
        slab.advance_nonuniform(count,1,1,dt,grid,bc);
#endif
    };
    for (int s=0; s<steps; ++s) {
        advance(one,1);
        one.gather(gathered ? &*gathered : nullptr);
        if (rank==0) {
            advance_nonuniform(*serial,1,1,1,dt,grid,bc);
            compare(*serial,*gathered,now,prev);
            q.observe(*gathered,dt);
        }
    }
    sends=guards=0;
    advance(whole,steps);
    CHECK(sends==(ranks==1 ? 0 : 2*steps));
#ifdef HEAT2D_NONUNIFORM_HYBRID
    CHECK(guards==(ranks==1 ? 0 : steps));
#elif defined(HEAT2D_NONUNIFORM_BATCH)
    CHECK(guards==1);
#else
    CHECK(guards==steps);
#endif
    whole.gather(gathered ? &*gathered : nullptr);
    if (rank==0) {
        compare(*serial,*gathered,now,prev);
#ifndef HEAT2D_NONUNIFORM_HYBRID
        CHECK(advance_nonuniform_omp(*omp,steps,1,1,dt,grid,bc)==4);
        compare(*serial,*omp,now,prev);
#endif
        CHECK(q.node<1e-12L && q.slab<1e-12L && q.step<1e-12L && q.cumulative<1e-11L);
        CHECK(ranks==1 ? q.interface_heat==0 : q.interface_heat>0);
        std::cout << n << ',' << dt << ',' << sends << ',' << guards << ',' << now << ','
                  << prev << ',' << q.node << ',' << q.slab << ',' << q.step
                  << ',' << q.cumulative << ',' << q.interface_heat << std::endl;
    }
}
} // namespace

int main(int argc,char** argv)
{
    int provided=0;
    init_thread=std::this_thread::get_id();
    MPI_Init_thread(&argc,&argv,MPI_THREAD_FUNNELED,&provided);
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    try {
        CHECK(provided>=MPI_THREAD_FUNNELED && argc>1);
#ifdef HEAT2D_NONUNIFORM_HYBRID
        CHECK(ranks==1 || ranks==2 || ranks==4);
        omp_set_dynamic(0);
#else
        CHECK(ranks==4);
#endif
        if (!rank)
            std::cout << std::setprecision(17)
                      << "n,dt,sendrecv,guards,current,previous,node,slab,step,cumulative,abs_cut_heat\n";
        for (int i=1; i<argc; ++i) check(heat2d::parse<int>(argv[i]));
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
