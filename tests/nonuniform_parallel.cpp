#include "nonuniform_heat.hpp"
#include <iomanip>
#include <iostream>
#include <limits>
#ifdef HEAT2D_NONUNIFORM_MPI
#include "heat2d/mixed_mpi.hpp"
#include <mpi.h>
#ifdef HEAT2D_NONUNIFORM_HYBRID
#include "heat2d/nonuniform_hybrid.hpp"
#include <omp.h>
#endif
#else
#include "heat2d/nonuniform_omp.hpp"
#include <omp.h>
#endif

namespace {
using namespace heat2d;
constexpr double alpha=0.5, k=2;
int rank=0, workers=1;
#ifdef HEAT2D_NONUNIFORM_HYBRID
int threads=1;
#endif

struct Report {
    int comparisons=0;
    double current=0, previous=0;
    void compare(const Field& ref, const Field& result)
    {
        for (int p=0; p<ref.cols()*ref.rows(); ++p) {
            const double a=std::abs(ref.current()[p]-result.current()[p]);
            const double b=std::abs(ref.next()[p]-result.next()[p]);
            CHECK(a<=1e-12 && b<=1e-12);
            current=std::max(current,a);
            previous=std::max(previous,b);
        }
        ++comparisons;
    }
};

Field initial(const RectilinearGrid& grid)
{
    Field f(grid.x.size(),grid.y.size());
    for (int j=0; j<f.rows(); ++j)
        for (int i=0; i<f.cols(); ++i) {
            const int p=j*f.cols()+i;
            f.exchange_data()[p]=20+0.5*i+0.25*j*j+(3*i+7*j)%5;
            f.next()[p]=-100-p;
        }
    return f;
}

// Scatter once. Gathering after intermediate steps must not reset the slab.
struct Run {
    Field result;
#ifdef HEAT2D_NONUNIFORM_MPI
    distributed::MixedSlab slab;
    explicit Run(const Field& f) : result(f), slab(f.cols(),f.rows())
    {
        slab.scatter(rank==0 ? &result : nullptr);
    }
    void gather() { slab.gather(rank==0 ? &result : nullptr); }
#else
    explicit Run(const Field& f) : result(f) {}
    void gather() {}
#endif

    void advance(int steps, double dt, const RectilinearGrid& grid, const Mixed& bc)
    {
#ifdef HEAT2D_NONUNIFORM_HYBRID
        distributed::advance_nonuniform_hybrid(slab,steps,alpha,k,dt,grid,bc,threads);
#elif defined(HEAT2D_NONUNIFORM_MPI)
        slab.advance_nonuniform(steps,alpha,k,dt,grid,bc);
#else
        CHECK(advance_nonuniform_omp(result,steps,alpha,k,dt,grid,bc)==workers);
#endif
        gather();
    }
};

void all_walls(Report& report, int rows)
{
    const RectilinearGrid grid{Axis::stretched(8,1.5,-0.58),Axis::stretched(rows-1,0.7,0.66)};
    const auto side=[](int id, int index)->Boundary {
        if (id%3==0) return Dirichlet{33};
        if (id%3==1) return NormalGradient{index-2.5};
        return Convection{3.5*index,8.25*index};
    };
    for (int code=0; code<81; ++code) {
        const Mixed bc{side(code,1),side(code/3,2),side(code/9,3),side(code/27,4)};
        const double dt=nonuniform_dt_limit(grid,alpha,k,bc);
        Field ref=initial(grid);
        Run test(ref);
        for (int n : {0,1,2,7,16}) {
            test.advance(n,dt,grid,bc);
            if (rank==0) {
                advance_nonuniform(ref,n,alpha,k,dt,grid,bc);
                report.compare(ref,test.result);
            }
        }
    }
}

void heat(Report& report, const char* name, const Mixed& bc)
{
    const RectilinearGrid grid{Axis({0,0.08,0.31,0.44,0.91,1.25,1.5}),Axis({0,0.16,0.22,0.49,0.75})};
    const double dt=0.8*nonuniform_dt_limit(grid,alpha,k,bc);
    Field ref=initial(grid);
    Run test(ref), blocks(ref), uninterrupted(ref);
#ifdef HEAT2D_NONUNIFORM_MPI
    const int parts=workers;
#else
    const int parts=1;
#endif
    audit::HeatAudit q(grid,alpha,k,bc,parts);
    for (int s=0; s<200; ++s) {
        test.advance(1,dt,grid,bc);
        if (rank==0) {
            advance_nonuniform(ref,1,alpha,k,dt,grid,bc);
            report.compare(ref,test.result);
            q.observe(test.result,dt);
        }
        if (s==95 || s==191 || s==199) {
            blocks.advance(s==199 ? 8 : 96,dt,grid,bc);
            if (rank==0) {
                Report checkpoint;
                checkpoint.compare(test.result,blocks.result);
            }
        }
    }
    uninterrupted.advance(200,dt,grid,bc);
    if (rank==0) {
        Report multi;
        multi.compare(test.result,uninterrupted.result);
        CHECK(q.node<1e-12L && q.slab<1e-12L && q.step<1e-12L && q.cumulative<1e-11L);
        CHECK(parts==1 ? q.interface_heat==0 : q.interface_heat>0);
        std::cout << name << ",200," << q.node << ',' << q.slab << ',' << q.step
                  << ',' << q.cumulative << ',' << q.interface_heat << '\n';
    }
}

// A rejected collective must leave both layers available to the caller.
void rejection()
{
    const RectilinearGrid grid{Axis({0,0.2,0.5,1}),Axis::stretched(4,1,0.5)};
    const Mixed bc{Dirichlet{1},NormalGradient{2},NormalGradient{},Convection{5,3}};
    const double dt=nonuniform_dt_limit(grid,alpha,k,bc);
    const Field f=initial(grid);
    Run test(f);
    auto unchanged=[&] {
        test.gather();
        if (rank==0) {
            CHECK(std::equal(f.current(),f.current()+20,test.result.current()));
            CHECK(std::equal(f.next(),f.next()+20,test.result.next()));
        }
    };
    must_throw<std::invalid_argument>([&]{test.advance(1,std::nextafter(dt,1.),grid,bc);});
    unchanged();
    auto wrong=grid;
    wrong.y=Axis::stretched(5,1,0.5);
    must_throw<std::invalid_argument>([&]{test.advance(1,dt,wrong,bc);});
    unchanged();
#ifdef HEAT2D_NONUNIFORM_HYBRID
    const auto reject_threads=[&](int count) {
        must_throw<std::invalid_argument>([&] {
            distributed::advance_nonuniform_hybrid(test.slab,1,alpha,k,dt,grid,bc,count);
        });
        unchanged();
    };
    reject_threads(0);
    reject_threads(-1);
    if (workers>1) reject_threads(rank==workers-1 ? threads+1 : threads);
#endif
#ifdef HEAT2D_NONUNIFORM_MPI
    if (workers>1) {
        auto other=grid;
        if (rank==workers-1) other.x=Axis({0,0.21,0.5,1});
        must_throw<std::invalid_argument>([&]{test.advance(1,dt/2,other,bc);});
        other=grid;
        if (rank==1) other.y=Axis::stretched(4,1,0.49);
        must_throw<std::invalid_argument>([&]{test.advance(1,dt/2,other,bc);});
        must_throw<std::invalid_argument>([&]{test.advance(rank==0 ? 0 : 2,dt,grid,bc);});
        auto walls=bc;
        if (rank==1) walls.right=NormalGradient{3};
        must_throw<std::invalid_argument>([&]{test.advance(1,dt,grid,walls);});
        unchanged();
    }
#endif
    // Only the physical bottom row overflows. No worker may exit mid-exchange.
    const Mixed strong{NormalGradient{},NormalGradient{},NormalGradient{1e307},NormalGradient{}};
    const double safe=nonuniform_dt_limit(grid,alpha,k,strong);
    for (int completed : {0,1,97}) {
        Field hot=f;
        // A unit-flux run locates a threshold between adjacent steps.
        // Include a failure in the second block after 97 successful swaps.
        Mixed unit=strong;
        unit.bottom=NormalGradient{1};
        Field ramp(4,5);
        advance_nonuniform(ramp,completed+1,alpha,k,safe,grid,unit);
        const double rise=0.5*(ramp.next()[0]+ramp.current()[0])*1e307;
        std::fill_n(hot.exchange_data(),20,std::numeric_limits<double>::max()-rise);
        Run failing(hot);
        advance_nonuniform(hot,completed,alpha,k,safe,grid,strong);
        must_throw<std::overflow_error>([&]{failing.advance(completed+3,safe,grid,strong);});
        failing.gather();
        if (rank==0)
            CHECK(std::equal(hot.current(),hot.current()+20,failing.result.current()));
    }
}

void check()
{
    rejection();
    Report report;
    all_walls(report,std::max(3,workers));
    all_walls(report,11);
    if (rank==0)
        std::cout << std::setprecision(17)
                  << "case,steps,max_node,max_slab,max_step,max_cumulative,abs_cut_heat\n";
    heat(report,"insulated",{});
    heat(report,"NRRN",{NormalGradient{-2},Convection{8,60},Convection{3,10},NormalGradient{3}});
    heat(report,"DRNR",{Dirichlet{40},Convection{2,0},NormalGradient{4},Convection{2,10}});
    heat(report,"NRDN",{NormalGradient{-2},Convection{8,60},Dirichlet{10},NormalGradient{3}});
    heat(report,"DNDR",{Dirichlet{30},NormalGradient{-1},Dirichlet{30},Convection{25,5}});
    if (rank==0) {
        CHECK(report.comparisons==1810);
        std::cerr << "workers=" << workers << " pairs=" << report.comparisons
                  << " max_current=" << report.current << " max_previous=" << report.previous << '\n';
    }
}
} // namespace

int main()
{
#ifdef HEAT2D_NONUNIFORM_MPI
#ifdef HEAT2D_NONUNIFORM_HYBRID
    int provided=0;
    MPI_Init_thread(nullptr,nullptr,MPI_THREAD_FUNNELED,&provided);
#else
    MPI_Init(nullptr,nullptr);
#endif
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&workers);
    try {
#ifdef HEAT2D_NONUNIFORM_HYBRID
        CHECK(provided>=MPI_THREAD_FUNNELED);
        omp_set_dynamic(0);
        threads=omp_get_max_threads();
#endif
        check();
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
#else
    workers=omp_get_max_threads();
    check();
#endif
}
