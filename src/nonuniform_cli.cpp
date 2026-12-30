#include "heat2d/nonuniform.hpp"
#include "mixed_boundary_cli.hpp"
#include <algorithm>
#include <iostream>
#include <optional>
#ifdef HEAT2D_NONUNIFORM_MPI
#include "heat2d/mixed_mpi.hpp"
#include <mpi.h>
#ifdef HEAT2D_NONUNIFORM_HYBRID
#include "heat2d/nonuniform_hybrid.hpp"
#include "mpi_thread.hpp"
#endif
#elif defined(HEAT2D_NONUNIFORM_OMP)
#include "heat2d/nonuniform_omp.hpp"
#endif

namespace {
using namespace heat2d;

int rank=0;

template<class Initial>
std::optional<Field> solve(const RectilinearGrid& grid, int steps, double k, double dt,
                           const Mixed& bc, Initial initial)
{
    const int cols=grid.x.size(), rows=grid.y.size();
    std::optional<Field> f;
    if (rank==0) {
        f.emplace(cols,rows);
        for (int j=0; j<rows; ++j)
            for (int i=0; i<cols; ++i)
                f->exchange_data()[static_cast<std::size_t>(j)*cols+i]=initial(i,j);
    }
#ifdef HEAT2D_NONUNIFORM_MPI
    distributed::MixedSlab slab(cols,rows);
    slab.scatter(f ? &*f : nullptr);
#ifdef HEAT2D_NONUNIFORM_HYBRID
    distributed::advance_nonuniform_hybrid(slab,steps,1,k,dt,grid,bc,omp_get_max_threads());
#else
    slab.advance_nonuniform(steps,1,k,dt,grid,bc);
#endif
    slab.gather(f ? &*f : nullptr);
#elif defined(HEAT2D_NONUNIFORM_OMP)
    advance_nonuniform_omp(*f,steps,1,k,dt,grid,bc);
#else
    advance_nonuniform(*f,steps,1,k,dt,grid,bc);
#endif
    return f;
}

double min_gap(const Axis& a)
{
    double gap=a.spacing(0);
    for (int i=1; i<a.size()-1; ++i) gap=std::min(gap,a.spacing(i));
    return gap;
}

// Homogeneous after subtracting the common ambient temperature.
void verify()
{
    const double a=3*pi/4, b=pi/4, k=2;
    const Mixed bc{Dirichlet{20},Convection{k*a,20},NormalGradient{},Convection{k*b,20}};
    const auto exact=[=](double x,double y,double t) {
        return 20+40*std::exp(-(a*a+b*b)*t)*std::sin(a*x)*std::cos(b*y);
    };
    double prev_max=0, prev_l2=0;
    if (rank==0)
        std::cout << "N,steps,dt,dt_limit,time,hx_min,hy_min,max_error,l2_error,edge_max,corner_max,order_max,order_l2\n";
    for (int n : {16,32,64,128}) {
        const RectilinearGrid grid{Axis::stretched(n,1,0.6),Axis::stretched(n,1,-0.4)};
        const auto& x=grid.x;
        const auto& y=grid.y;
        const double dt=1.0/(24*n*n), limit=nonuniform_dt_limit(grid,1,k,bc);
        const int steps=3*n*n/8;
        const auto f=solve(grid,steps,k,dt,bc,[&](int i,int j) {
            return exact(x.node(i),y.node(j),0);
        });
        if (!f) continue;
        double max_error=0, edge=0, corner=0, sum=0;
        for (int j=0; j<=n; ++j) {
            for (int i=0; i<=n; ++i) {
                const double e=std::abs(f->at(i,j)-exact(x.node(i),y.node(j),steps*dt));
                if (!std::isfinite(e)) throw std::runtime_error("non-finite field");
                max_error=std::max(max_error,e);
                sum+=x.width(i)*y.width(j)*e*e;
                const bool side=i==0 || i==n, end=j==0 || j==n;
                if (side && end) corner=std::max(corner,e);
                else if (side || end) edge=std::max(edge,e);
            }
        }
        const double l2=std::sqrt(sum);
        std::cout << n << ',' << steps << ',' << dt << ',' << limit << ',' << steps*dt
                  << ',' << min_gap(x) << ',' << min_gap(y) << ',' << max_error
                  << ',' << l2 << ',' << edge << ',' << corner << ',';
        if (n==16) std::cout << ",\n";
        else {
            const double pm=std::log2(prev_max/max_error), p2=std::log2(prev_l2/l2);
            std::cout << pm << ',' << p2 << '\n';
            if (n>=64 && !(pm>1.9 && pm<2.1 && p2>1.9 && p2<2.1))
                throw std::runtime_error("expected second-order convergence");
        }
        prev_max=max_error;
        prev_l2=l2;
    }
}

Axis axis(const char* intervals, const char* bias)
{
    const int n=parse<int>(intervals);
    if (n<2 || n>8192) throw std::invalid_argument("expected 2..8192 intervals");
    return Axis::stretched(n,1,parse<double>(bias));
}

void cli(int argc, char** argv)
{
    std::cout << std::setprecision(17);
    const std::string_view mode=argc>1 ? argv[1] : "";
    if (mode=="verify" && argc==2) {
        verify();
        return;
    }
    if (!((mode=="limit" && argc==10) || (mode=="uniform" && argc==13)))
        throw std::invalid_argument("expected verify | limit Nx Ny bx by L R B T | "
                                    "uniform Nx Ny bx by steps dt T0 L R B T");
    const RectilinearGrid grid{axis(argv[2],argv[4]),axis(argv[3],argv[5])};
    const Mixed bc{parse_side(argv[argc-4]),parse_side(argv[argc-3]),
                   parse_side(argv[argc-2]),parse_side(argv[argc-1])};
    if (mode=="limit") {
        const double limit=nonuniform_dt_limit(grid,1,1,bc);
        if (rank==0) std::cout << limit << '\n';
        return;
    }
    const int steps=parse<int>(argv[6]);
    const double dt=parse<double>(argv[7]), initial=parse<double>(argv[8]);
    if (!std::isfinite(initial)) throw std::invalid_argument("expected finite initial temperature");
    const auto f=solve(grid,steps,1,dt,bc,[initial](int,int) { return initial; });
    if (!f) return;
    std::cout << "i,j,x,y,u\n";
    for (int j=0; j<f->rows(); ++j)
        for (int i=0; i<f->cols(); ++i)
            std::cout << i << ',' << j << ',' << grid.x.node(i) << ',' << grid.y.node(j)
                      << ',' << f->at(i,j) << '\n';
}
} // namespace

int main(int argc, char** argv)
{
#ifdef HEAT2D_NONUNIFORM_MPI
#ifdef HEAT2D_NONUNIFORM_HYBRID
    if (!distributed::init_funneled(&argc,&argv)) return 1;
#else
    MPI_Init(&argc,&argv);
#endif
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
#endif
    int status=0;
    try {
        cli(argc,argv);
    } catch (const std::invalid_argument& e) {
        // Identical CLI inputs and collective parameter checks fail on every rank.
        if (rank==0) std::cerr << e.what() << '\n';
        status=1;
    } catch (const std::exception& e) {
        // Allocation or convergence checks can fail on root alone while
        // other ranks have already entered the next collective.
        if (rank==0) std::cerr << e.what() << '\n';
#ifdef HEAT2D_NONUNIFORM_MPI
        MPI_Abort(MPI_COMM_WORLD,1);
#endif
        return 1;
    }
#ifdef HEAT2D_NONUNIFORM_MPI
    MPI_Finalize();
#endif
    return status;
}
