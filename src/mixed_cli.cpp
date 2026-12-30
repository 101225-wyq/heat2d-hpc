#include "mixed_boundary_cli.hpp"
#include "wall_verify.hpp"
#include <algorithm>
#include <iostream>
#include <optional>
#include <sstream>
#ifdef HEAT2D_MIXED_MPI
#include "heat2d/mixed_mpi.hpp"
#include <mpi.h>
#ifdef HEAT2D_MIXED_HYBRID
#include "heat2d/mixed_hybrid.hpp"
#include "mpi_thread.hpp"
#endif
#elif defined(HEAT2D_MIXED_OMP)
#include "heat2d/mixed_omp.hpp"
#endif

namespace {
using namespace heat2d;

int rank=0;
#ifdef HEAT2D_MIXED_HYBRID
int poll_rows=0;
bool compact_walls=false;
distributed::MixedExchange exchange_mode=distributed::MixedExchange::blocking;
#endif

void run(Field* field, int n, int steps, double conductivity, double dt, Mixed bc)
{
    const double dx=1.0/n;
#ifdef HEAT2D_MIXED_MPI
    distributed::MixedSlab slab(n+1,n+1);
    slab.scatter(field);
#ifdef HEAT2D_MIXED_HYBRID
    distributed::advance_mixed_hybrid(slab,steps,1,conductivity,dt,dx,dx,bc,
                                          omp_get_max_threads(),nullptr,exchange_mode,poll_rows,compact_walls);
#else
    slab.advance(steps,1,conductivity,dt,dx,dx,bc);
#endif
    slab.gather(field);
#elif defined(HEAT2D_MIXED_OMP)
    advance_mixed_omp(*field,steps,1,conductivity,dt,dx,dx,bc);
#else
    advance_mixed(*field,steps,1,conductivity,dt,dx,dx,bc);
#endif
}

// sin(a*x) vanishes on the left, cos(b*y) has zero normal derivative
// on the bottom. At the right and top, -k*a*cot(a)=k*a, k*b*tan(b)=k*b.
constexpr double base=20, k=2;
constexpr double a=3*pi/4, b=pi/4;

Field mode(int n, double time)
{
    Field f(n+1,n+1);
    const double amplitude = 40*std::exp(-(a*a+b*b)*time);
    for (int j=0; j<=n; ++j)
        for (int i=0; i<=n; ++i)
            f.exchange_data()[j*(n+1)+i] = base + amplitude*std::sin(a*i/n)*std::cos(b*j/n);
    return f;
}

void verify()
{
    const Mixed bc{Dirichlet{base},Convection{k*a,base},NormalGradient{0},Convection{k*b,base}};
    // Only the small verification cases use a replicated field. Run the
    // same convergence assertions everywhere before the next collective.
    std::ostringstream silent;
    detail::verify_wall_mode(mode, [&](Field& f, int steps, double dt, double) {
        run(rank==0 ? &f : nullptr,f.cols()-1,steps,k,dt,bc);
#ifdef HEAT2D_MIXED_MPI
        MPI_Bcast(f.exchange_data(),f.cols()*f.rows(),MPI_DOUBLE,0,MPI_COMM_WORLD);
#endif
    },rank==0 ? std::cout : silent);
}
} // namespace

static int cli(int argc, char** argv)
{
    using namespace heat2d;
    try {
#ifdef HEAT2D_MIXED_HYBRID
        if (argc>1 && std::string_view(argv[1])=="--exchange") {
            if (argc<3) throw std::invalid_argument("missing exchange mode");
            compact_walls=std::string_view(argv[2])=="direct-compact";
            exchange_mode=compact_walls ? distributed::MixedExchange::direct
                                        : distributed::parse_mixed_exchange(argv[2]);
            argc-=2;
            argv+=2;
            if (distributed::uses_polling(exchange_mode)) {
                if (argc<3 || std::string_view(argv[1])!="--poll-rows")
                    throw std::invalid_argument("expected --poll-rows K after the polling mode");
                poll_rows=parse<int>(argv[2]);
                if (poll_rows<=0) throw std::invalid_argument("expected a positive poll interval");
                argc-=2;
                argv+=2;
            }
        }
#endif
        std::cout << std::setprecision(17);
        const std::string_view op = argc>1 ? argv[1] : "";
        if (argc==2 && op=="verify") {
            verify();
            return 0;
        }
        if (!((argc==7 && op=="limit") || (argc==10 && op=="uniform")))
            throw std::invalid_argument("verify | limit N L R B T | uniform N steps dt T0 L R B T");
        const int n=parse<int>(argv[2]);
        if (n<2 || n>8192) throw std::invalid_argument("expected 2..8192 intervals");
        const double dx=1.0/n;
        const Mixed bc{parse_side(argv[argc-4]),parse_side(argv[argc-3]),
                       parse_side(argv[argc-2]),parse_side(argv[argc-1])};
        const double dt_max=mixed_dt_limit(1,1,dx,dx,bc);
        if (op=="limit") {
            if (rank==0) std::cout << dt_max << '\n';
            return 0;
        }
        const int steps=parse<int>(argv[3]);
        const double dt=parse<double>(argv[4]), initial=parse<double>(argv[5]);
        if (!std::isfinite(initial)) throw std::invalid_argument("non-finite initial temperature");
        if (steps<0 || !(dt>0 && dt<=dt_max)) {
            if (rank==0) std::cerr << std::setprecision(17) << "expected steps >= 0 and 0 < dt <= " << dt_max << '\n';
            return 1;
        }
        std::optional<Field> f;
        if (rank==0) {
            f.emplace(n+1,n+1);
            std::fill_n(f->exchange_data(),(n+1)*(n+1),initial);
        }
        run(f ? &*f : nullptr,n,steps,1,dt,bc);
        if (f) write_field(std::cout,*f);
        return 0;
    } catch (const std::exception& e) {
        if (rank==0) std::cerr << e.what() << '\n';
        return 1;
    }
}

int main(int argc, char** argv)
{
#ifdef HEAT2D_MIXED_MPI
#ifdef HEAT2D_MIXED_HYBRID
    if (!heat2d::distributed::init_funneled(&argc,&argv)) {
        std::cerr << "need MPI_THREAD_FUNNELED support\n";
        return 1;
    }
#else
    MPI_Init(&argc,&argv);
#endif
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
#endif
    const int status=cli(argc,argv);
#ifdef HEAT2D_MIXED_MPI
    MPI_Finalize();
#endif
    return status;
}
