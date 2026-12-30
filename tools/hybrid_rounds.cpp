// Single-host diagnostic. Only this benchmark interposes MPI_Sendrecv.
#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "placement.hpp"
#include <sys/resource.h>
#include <sched.h>
#include <time.h>
#include <iomanip>
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

double seconds(clockid_t clock)
{
    timespec t{};
    if (clock_gettime(clock, &t)) return -1;
    return t.tv_sec + t.tv_nsec*1e-9;
}

// Shared CLOCK_MONOTONIC on one Linux host. Each physical step sends
// upward (receive from rank+1), then downward (receive from rank-1).
struct Calls {
    std::vector<double> stamps;
    int count = 0;
    bool active = false;
} calls;
}

extern "C" int MPI_Sendrecv(const void* send, int sn, MPI_Datatype st, int dst, int stag,
                            void* recv, int rn, MPI_Datatype rt, int src, int rtag,
                            MPI_Comm comm, MPI_Status* status)
{
    if (!calls.active)
        return PMPI_Sendrecv(send,sn,st,dst,stag,recv,rn,rt,src,rtag,comm,status);
    const auto i = calls.count++;
    if (i < 0 || 2*i+1 >= static_cast<int>(calls.stamps.size()) || stag != i%2 || rtag != stag)
        MPI_Abort(comm, 2);
    calls.stamps[2*i] = seconds(CLOCK_MONOTONIC);
    const int rc = PMPI_Sendrecv(send,sn,st,dst,stag,recv,rn,rt,src,rtag,comm,status);
    calls.stamps[2*i+1] = seconds(CLOCK_MONOTONIC);
    return rc;
}

namespace {
struct Stamp {
    std::thread::id owner;
    int cpu = -1;
    double wall = 0, run = 0;
    rusage usage{};
};

void sample(std::vector<Stamp>& stamps)
{
    const int team = static_cast<int>(stamps.size());
    #pragma omp parallel num_threads(team) default(none) shared(stamps)
    {
        auto& s = stamps[omp_get_thread_num()];
        s.owner = std::this_thread::get_id();
        s.wall = seconds(CLOCK_MONOTONIC);
        s.run = seconds(CLOCK_THREAD_CPUTIME_ID);
        s.cpu = getrusage(RUSAGE_THREAD,&s.usage) ? -1 : sched_getcpu();
    }
}

using Row = std::array<double,25>;

void emit(World w, int team, int rep, double elapsed, const AdaptiveDecision& d,
          const std::vector<Stamp>& before, const std::vector<Stamp>& after,
          const std::vector<HybridTimes>& profile, const TeamCounters& pmu,
          const std::vector<SplitSample>* windows)
{
    std::vector<Row> local(team), all(team*w.size);
    const int n = static_cast<int>(calls.stamps.size());
    if (2*calls.count != n) throw std::runtime_error("missing halo call");
    std::vector<double> times(n*w.size);
    MPI_Gather(calls.stamps.data(),n,MPI_DOUBLE,times.data(),n,MPI_DOUBLE,0,MPI_COMM_WORLD);
    for (int i=0; i<team; ++i) {
        const auto& a = before[i];
        const auto& b = after[i];
        const auto& p = profile[i];
        if (pmu.owner(i)!=a.owner || a.owner!=b.owner || p.owner!=a.owner ||
            a.cpu<0 || a.cpu!=b.cpu || a.run<0 || a.wall<0 || b.wall<=a.wall || b.run<=a.run)
            throw std::runtime_error("thread identity, CPU or clock changed");
        auto& r = local[i];
        r = {elapsed, double(a.cpu), b.wall-a.wall, b.run-a.run,
             double(b.usage.ru_nvcsw-a.usage.ru_nvcsw), double(b.usage.ru_nivcsw-a.usage.ru_nivcsw),
             double(b.usage.ru_minflt-a.usage.ru_minflt), double(b.usage.ru_majflt-a.usage.ru_majflt),
             p.compute,p.finish,p.bulk_wait,p.edge_wait,p.exchange,double(p.rows),
             double(d.shift),d.mpi,d.primary,d.worker,double(p.blocks)};
        const auto values = pmu.values(i);
        std::copy(values.begin(),values.end(),r.begin()+19);
    }
    const int width = team*static_cast<int>(Row{}.size());
    MPI_Gather(local.data(),width,MPI_DOUBLE,all.data(),width,MPI_DOUBLE,0,MPI_COMM_WORLD);
    if (w.rank) return;
    for (int r=0; r<w.size; ++r) {
        double duration=0, late=0, longest=0, largest_gap=0;
        std::size_t window = 0;
        int end = windows && !windows->empty() ? windows->front().blocks*32 : n;
        double base = 0, gap = 0;
        for (int j=0; j<n; j+=2) {
            const int peer = r + ((j/2)%2 ? -1 : 1);
            const double start = times[r*n+j], stop = times[r*n+j+1];
            if (start<=0 || stop<start) throw std::runtime_error("bad PMPI clock");
            duration += stop-start;
            longest = std::max(longest,stop-start);
            if (peer>=0 && peer<w.size) {
                const double other = times[peer*n+j];
                if (other > stop) throw std::runtime_error("incompatible host clocks or halo order");
                late += std::max(0.,other-start);
                largest_gap = std::max(largest_gap,other-start);
            }
            // Four timestamps per step. Emit the final unadjusted interval too.
            if (windows && j+2==end) {
                std::cout << "interval," << rep << ',' << r << ',' << end/4 << ','
                          << duration-base << ',' << late-gap << '\n';
                base = duration;
                gap = late;
                ++window;
                end = window<windows->size() ? end+(*windows)[window].blocks*32 : n;
            }
        }
        std::cout << "mpi," << rep << ',' << r << ',' << n/2 << ',' << duration << ','
                  << late << ',' << longest << ',' << largest_gap << '\n';
        for (int i=0; i<team; ++i) {
            std::cout << "thread," << rep << ',' << r << ',' << i;
            for (double v : all[r*team+i]) std::cout << ',' << v;
            std::cout << '\n';
        }
    }
}

void emit_splits(World w, int rep, const std::vector<SplitSample>& splits)
{
    for (const auto& s : splits) {
        const double fields[] = {double(s.blocks),double(s.before),double(s.after),
                                 s.primary,s.worker,s.exchange};
        std::vector<double> result(6*w.size);
        MPI_Gather(fields,6,MPI_DOUBLE,result.data(),6,MPI_DOUBLE,0,MPI_COMM_WORLD);
        if (!w.rank)
            for (int rank=0; rank<w.size; ++rank) {
                std::cout << "split," << rep << ',' << rank;
                for (int k=0; k<6; ++k) std::cout << ',' << result[6*rank+k];
                std::cout << '\n';
            }
    }
}

void run(World w, int nx, int ny, int steps, int team, int repeat, bool diag, Schedule mode,
         Block8Timing timing, std::string_view placements)
{
    check_size(nx,ny);
    if (team<2 || team>16 || w.size<2 || ny/w.size/team<10 || repeat<1 || repeat>128 ||
        !adaptive::local_probe(steps,nx+2,(ny+w.size-1)/w.size,team))
        throw std::invalid_argument("expected large, short, hybrid configuration");
    const bool eight = mode==Schedule::steady8;
    if (eight && (team!=2 || ny/w.size<128))
        throw std::invalid_argument("eight-step diagnostics require 2 threads and 128 rows per rank");
    if (!placements.empty() && (!eight || w.size!=4 || steps!=96 ||
            timing.steps()!=Block8Timing{}.steps() || timing.relax_cap ||
            placements.size()!=static_cast<std::size_t>(repeat) ||
            placements.find_first_not_of("ABCDEFGHIJ")!=std::string_view::npos))
        throw std::invalid_argument("placements require 4x2, 96 steps, adaptive-block8 8,24 and one A-J per solve");
    int prefix=4, cuts=0;
    if (eight) {
        prefix=0;
        for (int end : timing.steps()) {
            if (!end || end+8>steps) break;
            prefix=end;
            ++cuts;
        }
    }
    MPI_Comm peers;
    MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,&peers);
    int size = 0;
    MPI_Comm_size(peers,&size);
    MPI_Comm_free(&peers);
    if (size!=w.size) throw std::runtime_error("round diagnostics require a single host");
    const Partition part(w,nx+2,ny);
    const auto rate = experiment_rate(nx,ny);
    std::optional<Field> reference, result;
    if (!w.rank) {
        reference = experiment_field(nx,ny);
        result.emplace(nx+2,ny+2);
        std::cout << std::setprecision(17);
    }
    Field initial(nx+2,part.owned+2);
    scatter(w,part,reference ? &*reference : nullptr,initial);
    if (!w.rank) advance(*reference,rate,steps);
    Field f = initial;
    TeamCounters pmu(team,diag);
    const auto base = placements.empty() ? Placement{} : placement(w,pmu);
    std::vector<Stamp> before(team), after(team);
    std::vector<HybridTimes> profile(team);
    std::vector<AdaptiveDecision> trace;
    std::vector<SplitSample> splits;
    splits.reserve(16);
    trace.reserve(1);
    calls.stamps.resize(4*steps);
    for (int rep=0; rep<=repeat; ++rep) {
        const char code = rep && !placements.empty() ? placements[rep-1] : 'A';
        Placement observed{};
        if (!placements.empty()) {
            const auto target = mapped(base,code);
            MPI_Barrier(MPI_COMM_WORLD);
            // Bind even when the previous layout was identical. Check again
            // without rebinding after the solve, outside both timing windows.
            observed = placement(w,pmu,&target);
        }
        f=initial;
        trace.clear();
        splits.clear();
        calls.count=0;
        calls.active=diag;
        const Hybrid plan{team,mode,diag ? &trace : nullptr,false,diag ? &splits : nullptr,timing};
        MPI_Barrier(MPI_COMM_WORLD);
        if (diag) {
            sample(before);
            pmu.start();
        }
        const double start=MPI_Wtime();
        if (diag) advance_partition<true>(f,part,rate,steps,plan,profile.data());
        else advance_partition(f,part,rate,steps,plan);
        const double elapsed=MPI_Wtime()-start;
        if (diag) {
            pmu.stop();
            sample(after);
            calls.active=false;
        }
        if (!placements.empty() && placement(w,pmu)!=observed)
            throw std::runtime_error("thread placement changed during solve");
        double wall=0, diff[2]{};
        MPI_Reduce(&elapsed,&wall,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
        for (double& error : diff) {
            gather(w,part,f,result ? &*result : nullptr);
            if (!w.rank) {
                error=max_difference(*result,*reference);
                if (!(error>=0 && error<=1e-12)) throw std::runtime_error("two-layer mismatch");
                reference->swap_buffers();
            }
            f.swap_buffers();
        }
        if (diag && (trace.size()!=1 || trace[0].prefix!=prefix || trace[0].reductions ||
                     (eight && static_cast<int>(splits.size())!=cuts)))
            throw std::runtime_error("wrong probe path");
        if (!rep) continue;
        if (!w.rank && !placements.empty()) {
            std::cout << "place," << rep << ',' << code;
            for (int cpu : observed) std::cout << ',' << cpu;
            std::cout << '\n';
        }
        if (!w.rank)
            std::cout << "solve," << rep << ',' << wall << ',' << diff[0] << ',' << diff[1] << '\n';
        if (diag) {
            emit(w,team,rep,elapsed,trace.front(),before,after,profile,pmu,eight ? &splits : nullptr);
            emit_splits(w,rep,splits);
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
        const bool swap = argc==12 && std::string_view(argv[10])=="--placements" && argv[11][0];
        const bool relax = argc==11 && std::string_view(argv[10])=="--relax-cap";
        if ((argc!=9 && argc!=10 && !relax && !swap) ||
            (std::string_view(argv[7])!="time" && std::string_view(argv[7])!="diag"))
            throw std::invalid_argument("NX NY STEPS TEAM BATCH REPEAT time|diag MODE "
                                        "[STEPS_TO_ADJUST [--relax-cap | --placements CODES]]");
        const std::string_view name = argv[8];
        const Schedule mode = name=="nonnegative" ? Schedule::nonnegative :
                              name=="feedback" ? Schedule::feedback :
                              name=="periodic" ? Schedule::periodic : parse_schedule(name);
        if (mode!=Schedule::front4 && mode!=Schedule::nonnegative &&
            mode!=Schedule::feedback && mode!=Schedule::periodic && mode!=Schedule::steady8)
            throw std::invalid_argument("expected four-step or adaptive-block8 schedule");
        if (argc>=10 && mode!=Schedule::steady8)
            throw std::invalid_argument("adjustment steps require adaptive-block8");
        auto timing = argc>=10 ? Block8Timing(argv[9]) : Block8Timing{};
        timing.relax_cap = relax;
        run(w,parse<int>(argv[1]),parse<int>(argv[2]),parse<int>(argv[3]),parse<int>(argv[4]),
            parse<int>(argv[6]),std::string_view(argv[7])=="diag",mode,
            timing,swap ? argv[11] : "");
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
    }
    MPI_Finalize();
}
