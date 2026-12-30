#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "team_counters.hpp"
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

// Each schedule occupies each position once and follows every other
// schedule once in eight measured rounds. Mirror positions in batch B.
constexpr std::array<int,8> order{0,1,7,2,6,3,5,4};
static_assert(order.size() == hybrid_modes.size());

void measure(World w, int nx, int ny, int steps, int team, bool reverse, std::string_view kind)
{
    const bool profile = kind != "time", counters = kind == "counters";
    const int cols = nx+2;
    const Partition part(w,cols,ny);
    const auto r = experiment_rate(nx,ny);
    TeamCounters groups(team,counters);
    std::vector<HybridTimes> stats(team);
    std::optional<Field> reference, result;
    if (!w.rank) {
        reference = experiment_field(nx,ny);
        result.emplace(cols,ny+2);
    }
    Field initial(cols,part.owned+2);
    scatter(w,part,reference ? &*reference : nullptr,initial);
    if (!w.rank) {
        advance(*reference,r,steps);
        std::cout << "repeat,position,mode,rank,thread,rows,seconds,max_s,mpi,ready,work,finish,"
                     "enabled_ns,running_ns,cycles,instructions,references,misses,diff\n"
                  << std::setprecision(17);
    }
    const int width = profile ? team : 1;
    // One contiguous MPI record per thread, or per rank for timed solves.
    constexpr int fields = 12;
    std::vector<double> send(width*fields), recv(w.size*width*fields);
    Field f = initial;
    const int repeats = profile ? 5 : 8;
    for (int rep=0; rep<=repeats; ++rep) {
        for (int pos=0; pos<8; ++pos) {
            const int i = (order[reverse ? 7-pos : pos] + rep + (reverse ? 3 : 0))%8;
            const Hybrid plan{team,hybrid_modes[i]};
            f = initial;
            MPI_Barrier(MPI_COMM_WORLD);
            if (profile) groups.start();
            const double start = MPI_Wtime();
            if (profile)
                advance_partition<true>(f,part,r,steps,plan,stats.data());
            else
                advance_partition(f,part,r,steps,plan);
            const double elapsed = MPI_Wtime()-start;
            if (profile) groups.stop();
            double slowest = 0;
            MPI_Reduce(&elapsed,&slowest,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);

            // Compare both owned layers, even during warm-up and PMU runs.
            double diff = 0;
            for (int layer=0; layer<2; ++layer) {
                gather(w,part,f,result ? &*result : nullptr);
                if (!w.rank) {
                    diff = std::max(diff,max_difference(*result,*reference));
                    reference->swap_buffers();
                }
                f.swap_buffers();
            }
            if (diff > 1e-12 || !(elapsed > 0))
                throw std::runtime_error("invalid time or field mismatch");

            for (int t=0; t<width; ++t) {
                const auto& s = stats[t];
                if (counters && s.owner != groups.owner(t))
                    throw std::runtime_error("OpenMP worker changed since perf_event_open");
                auto* a = send.data()+t*fields;
                a[0] = profile ? double(s.rows)/steps : part.owned;
                a[1] = elapsed;
                a[2] = s.exchange;
                a[3] = s.ready;
                a[4] = s.compute;
                a[5] = s.finish;
                const auto events = groups.values(t);
                for (int k=0; k<6; ++k) {
                    if (events[k] >= (1ULL<<53))
                        throw std::runtime_error("counter too large for exact MPI record");
                    a[6+k] = static_cast<double>(events[k]);
                }
            }
            if (rep == 0) continue;
            MPI_Gather(send.data(),fields*width,MPI_DOUBLE,recv.data(),fields*width,MPI_DOUBLE,
                       0,MPI_COMM_WORLD);
            if (w.rank) continue;
            for (int k=0; k<w.size*width; ++k) {
                const auto* a = recv.data()+k*fields;
                std::cout << rep << ',' << pos+1 << ',' << hybrid_names[i] << ','
                          << k/width << ',' << (profile ? k%width : -1) << ','
                          << a[0] << ',' << a[1] << ',' << slowest;
                for (int j=2; j<fields; ++j) std::cout << ',' << a[j];
                std::cout << ',' << diff << '\n';
            }
        }
    }
}
}

int main(int argc, char** argv)
{
    if (!init_funneled(&argc,&argv)) return 1;
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD,&w.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&w.size);
    try {
        if (argc!=7)
            throw std::invalid_argument("usage: hybrid_balance NX NY STEPS THREADS A|B time|profile|counters");
        const int nx=parse<int>(argv[1]), ny=parse<int>(argv[2]);
        const int steps=parse<int>(argv[3]), team=parse<int>(argv[4]);
        const std::string_view batch=argv[5], kind=argv[6];
        check_size(nx,ny);
        if (steps<1 || steps>1000000000 || team<1 || team>1024 ||
            (batch!="A" && batch!="B") || (kind!="time" && kind!="profile" && kind!="counters"))
            throw std::invalid_argument("invalid hybrid balance arguments");
        measure(w,nx,ny,steps,team,batch=="B",kind);
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
