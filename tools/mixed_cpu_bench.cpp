// Disposable Linux instrumentation. Compile the solver a second time so
// neither the event probes nor the per-range branches reach production.
#include "mixed_cpu_probe.hpp"
#include "mixed_irq_watch.hpp"
#include <sys/stat.h>
#include "mixed_cases.hpp"
#include "mixed_placement.hpp"
#include "../src/mpi_thread.hpp"
#include "heat2d/mixed_hybrid.hpp"
#include <exception>
#include <iostream>
#include <optional>
#include <sstream>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;
using bench::Level;
using bench::Team;
constexpr int n=256, steps=96;
constexpr double h=1.0/n, dt=h*h/8;

Level level(std::string_view name)
{
    if (name=="off") return Level::off;
    if (name=="wall") return Level::wall;
    if (name=="cpu") return Level::cpu;
    if (name=="all") return Level::all;
    if (name=="sparse") return Level::sparse;
    if (name=="control") return Level::control;
    if (name=="thin") return Level::thin;
    if (name=="watch") return Level::watch;
    if (name=="pulse") return Level::pulse;
    throw std::invalid_argument("unknown sampling level");
}

template<class F>
void per_thread(const F& fn)
{
    std::exception_ptr errors[2];
    int actual=0;
    #pragma omp parallel num_threads(2) shared(errors,actual)
    {
        const int id=omp_get_thread_num();
        if (!id) actual=omp_get_num_threads();
        try { fn(bench::recorders[id]); }
        catch (...) { errors[id]=std::current_exception(); }
    }
    for (const auto& err : errors) if (err) std::rethrow_exception(err);
    if (actual!=2) throw std::runtime_error("team must have two threads");
}

void emit(const Team& team)
{
    std::ostringstream text;
    for (int t=0; t<2; ++t) {
        const auto& r=bench::recorders[t];
        text << "worker," << team.rank << ',' << t << ',' << team.cpus[2*team.rank+t]
             << ',' << r.count << ',' << r.events.size()/2 << '\n';
        for (std::size_t j=0; j<r.count; ++j) {
            const auto& s=r.data[j];
            text << "slice," << s.step << ',' << s.begin << ',' << s.end << ',' << s.outer
                 << ',' << s.start << ',' << s.stop << ',' << s.last << ',' << s.cpu << ','
                 << s.cycles << ',' << s.ins << ',' << s.enabled << ',' << s.running << '\n';
        }
        for (std::size_t j=0; j<r.events.size(); j+=2)
            text << "switch," << r.events[j].ns << ',' << r.events[j+1].ns << ','
                 << r.events[j].preempt << '\n';
    }
    const std::string local=text.str();
    int bytes=static_cast<int>(local.size()), lengths[4]{}, offsets[4]{};
    MPI_Gather(&bytes,1,MPI_INT,lengths,1,MPI_INT,0,MPI_COMM_WORLD);
    for (int i=1; i<4; ++i) offsets[i]=offsets[i-1]+lengths[i-1];
    std::vector<char> output(offsets[3]+lengths[3]);
    MPI_Gatherv(local.data(),bytes,MPI_CHAR,output.data(),lengths,offsets,MPI_CHAR,0,MPI_COMM_WORLD);
    if (!team.rank) std::cout.write(output.data(),output.size());
}

void run(const Team& team, int offset, std::string_view arg)
{
    if (arg.substr(0,4)!="256:") throw std::invalid_argument("expected 256:mode:level");
    arg.remove_prefix(4);
    const auto sep=arg.find(':');
    if (sep==arg.npos) throw std::invalid_argument("missing level");
    const auto mode=parse_mixed_exchange(arg.substr(0,sep));
    const auto kind=level(arg.substr(sep+1));
    if (mode!=MixedExchange::direct &&
        !(wide_family(mode) && mixed_wide_available()))
        throw std::invalid_argument("requires direct or supported vector kernels");
    if ((!bench::low_rate(kind) && kind!=Level::off && offset>=8) ||
        (kind==Level::pulse && offset!=15))
        throw std::invalid_argument("offset does not match sampling level");
    const auto bc=bench::walls("DRNR");
    std::optional<Field> seed, expected, actual;
    if (!team.rank) {
        seed.emplace(bench::initial(n));
        expected=*seed;
        advance_mixed(*expected,steps,1,1,dt,h,h,bc);
        actual.emplace(n+1,n+1);
    }
    MixedSlab slab(n+1,n+1);
    const auto solve=[&](int count) {
        advance_mixed_hybrid(slab,count,1,1,dt,h,h,bc,2,nullptr,mode,16);
    };
    slab.scatter(team.rank ? nullptr : &*seed);
    solve(8);
    slab.scatter(team.rank ? nullptr : &*seed);
    placement(team,false);
    MPI_Barrier(MPI_COMM_WORLD);
    const double t0=MPI_Wtime();
    per_thread([&](auto& r) { r.prepare(kind,offset,team.rank); });
    std::optional<bench::IrqWatch> observer;
    if (!team.rank && (kind==Level::watch || kind==Level::pulse))
        observer.emplace(team.cpus);
    const double t1=MPI_Wtime();
    MPI_Barrier(MPI_COMM_WORLD);
    const auto start=bench::clock_ns(CLOCK_MONOTONIC);
    const auto utc=bench::clock_ns(CLOCK_REALTIME);
    const auto synced=bench::clock_ns(CLOCK_MONOTONIC);
    const double t2=MPI_Wtime();
    solve(steps);
    const double t3=MPI_Wtime();
    per_thread([](auto& r) { r.finish(); });
    if (kind==Level::watch || kind==Level::pulse) MPI_Barrier(MPI_COMM_WORLD);
    if (observer) observer->join();
    const auto end=bench::clock_ns(CLOCK_MONOTONIC);
    const double cleanup=MPI_Wtime();
    const double local[]{t1-t0,t3-t2,cleanup-t3};
    double worst[3]{};
    MPI_Reduce(local,worst,3,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
    placement(team,false);
    slab.gather(team.rank ? nullptr : &*actual);
    if (!team.rank) {
        const double current=max_difference(*actual,*expected);
        actual->swap_buffers();
        expected->swap_buffers();
        const double previous=max_difference(*actual,*expected);
        if (!(current<=1e-12 && previous<=1e-12))
            throw std::runtime_error("two-layer mismatch");
        if (bench::low_rate(kind)) {
            std::cout<<"anchor,"<<start<<','<<utc<<','<<synced<<','<<end<<'\n';
            if (observer) observer->emit(std::cout);
        }
        std::cout << "case," << arg << ',' << worst[0] << ',' << worst[1] << ',' << worst[2]
                  << ',' << current << ',' << previous << '\n';
    }
    emit(team);
}
} // namespace

int main(int argc, char** argv)
{
    if (!init_funneled(&argc,&argv)) return 1;
    Team team{};
    MPI_Comm_rank(MPI_COMM_WORLD,&team.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&team.ranks);
    try {
        if (argc<11 || team.ranks!=4)
            throw std::invalid_argument("expected 4 ranks, offset, 8 CPUs and cases");
        team.threads=2;
        const int offset=parse<int>(argv[1]);
        if (offset<0 || offset>=16) throw std::invalid_argument("bad sampling offset");
        bench::parse_cpus(team,argv+2);
        MPI_Comm node;
        MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,team.rank,MPI_INFO_NULL,&node);
        int ranks=0;
        MPI_Comm_size(node,&ranks);
        MPI_Comm_free(&node);
        struct stat ns{};
        if (ranks!=4 || stat("/proc/self/ns/time",&ns)!=0)
            throw std::runtime_error("single host and time namespace required");
        std::uint64_t identity[]{ns.st_dev,ns.st_ino};
        MPI_Bcast(identity,2,MPI_UINT64_T,0,MPI_COMM_WORLD);
        if (identity[0]!=ns.st_dev || identity[1]!=ns.st_ino)
            throw std::runtime_error("different Linux time namespaces");
        placement(team,true);
        std::cout << std::setprecision(17);
        for (int i=10; i<argc; ++i) run(team,offset,argv[i]);
    } catch (const std::exception& e) {
        std::cerr << "rank " << team.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
