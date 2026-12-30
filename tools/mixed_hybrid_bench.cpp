// Linux fixed-core benchmark. One MPI job runs the same ordered list of
// cases as the other team shapes in its block. Only rank 0 prints records.
#include "mixed_cases.hpp"
#include "mixed_placement.hpp"
#include "../src/mpi_thread.hpp"
#include "heat2d/mixed_hybrid.hpp"
#ifdef HEAT2D_CUT_PROBE
#include "mixed_cut_probe.hpp"
#endif
#include <algorithm>
#include <array>
#include <sys/stat.h>
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;
using bench::Team;
using bench::cores;
constexpr int steps=96;

// MPI_Wtime has process-local origins. Only compare clock_gettime stamps
// for ranks that share a node and the same Linux time namespace.
void common_clock(const Team& team)
{
    MPI_Comm node;
    MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,team.rank,MPI_INFO_NULL,&node);
    int local=0;
    MPI_Comm_size(node,&local);
    MPI_Comm_free(&node);
    struct stat ns{};
    if (local!=team.ranks || stat("/proc/self/ns/time",&ns)!=0)
        throw std::runtime_error("cannot verify a single-node monotonic clock");
    std::uint64_t identity[]{ns.st_dev,ns.st_ino};
    MPI_Bcast(identity,2,MPI_UINT64_T,0,MPI_COMM_WORLD);
    if (identity[0]!=ns.st_dev || identity[1]!=ns.st_ino)
        throw std::runtime_error("different Linux time namespaces");
}

void dump_steps(const Team& team, const MixedStepTrace* timeline, int phase=-1)
{
#ifdef HEAT2D_ONSET_PROBE
    constexpr int width=25;
#elif defined(HEAT2D_ARRIVAL_PROBE)
    constexpr int width=14;
#else
    constexpr int width=12;
#endif
    using Events=std::array<std::uint64_t,width>;
    std::array<Events,steps> local{};
    std::array<Events,4*steps> all{};
    for (int s=0; s<steps; ++s) {
        const auto& p=timeline[s];
        const auto& w=timeline[steps+s];
        local[s]={p.begin_ns,p.posted_ns,p.ready_ns,p.received_ns,p.edges_ns,p.sent_ns,
                  p.arrive_ns,p.leave_ns,p.test_ns,w.begin_ns,w.arrive_ns,w.leave_ns};
#ifdef HEAT2D_ARRIVAL_PROBE
        local[s][12]=bench::poll_samples[s].sweep_ns;
        local[s][13]=bench::poll_samples[s].mask;
#ifdef HEAT2D_ONSET_PROBE
        std::copy_n(bench::posting[s],3,local[s].begin()+14);
        if (s==bench::window_start(phase)+15) {
            for (int id=0; id<2; ++id)
                std::copy_n(bench::usage[id].counts,4,local[s].begin()+17+4*id);
        }
#endif
#endif
    }
    static_assert(sizeof(Events)==width*sizeof(std::uint64_t));
    MPI_Gather(local.data(),steps*width,MPI_UINT64_T,all.data(),steps*width,
               MPI_UINT64_T,0,MPI_COMM_WORLD);
    if (team.rank) return;
#ifdef HEAT2D_ONSET_PROBE
    const int initial=bench::window_start(phase);
#else
    const int initial=std::max(0,phase);
#endif
    std::uint64_t origin=all[initial][0];
    for (int rank=0; rank<4; ++rank) {
        const auto& first=all[rank*steps+initial];
        origin=std::min({origin, first[0], first[9]});
    }
    for (int s=0; s<steps; ++s) {
#ifdef HEAT2D_CUT_PROBE
        if (phase>=0 && !bench::cut_enabled(s,phase)) continue;
#endif
        for (int rank=0; rank<4; ++rank) {
            const auto& record=all[rank*steps+s];
            std::cout << "step," << rank << ',' << s+1;
            for (int i=0; i<width; ++i) {
                const bool timepoint=i!=8 && i!=13 && i<17;
                if (timepoint && (!record[i] || record[i]<origin))
                    throw std::runtime_error("invalid trace timestamp");
                std::cout << ',' << (timepoint ? record[i]-origin : record[i]);
            }
            std::cout << '\n';
        }
    }
}

struct Trial {
    double advance=0, total=0, current=0, previous=0;
};

void sample(const Team& team, int n, std::string_view name, bool profile_first)
{
    if (n!=256 && n!=1024) throw std::invalid_argument("invalid size");
    // N:layout preserves the original blocking records. N:layout:mode
    // requests a paired exchange experiment and adds post/wait diagnostics.
    const auto sep=name.find(':');
    const auto bc=bench::walls(name.substr(0,sep));
    // N:layout:mode:interval also emits progress counters. Leave archived
    // commands and the two earlier CSV formats unchanged.
    auto options=sep==name.npos ? std::string_view("blocking") : name.substr(sep+1);
    // Opt in to extra thread counters without changing earlier CSV formats.
    constexpr std::string_view single=":plain";
#ifdef HEAT2D_CUT_PROBE
#ifdef HEAT2D_ARRIVAL_PROBE
    std::fill_n(bench::poll_samples,steps,bench::PollSample{});
#endif
    // Sample the same phase on both threads and all ranks. The warmup and
    // the matched :plain control run with the phase disabled.
    int phase=-1;
    bench::cut_phase=-1;
    if (options.size()>=3 && options.substr(options.size()-3,2)==":s" &&
        options.back()>='0' && options.back()<='7') {
        phase=options.back()-'0';
        options.remove_suffix(3);
    }
    if (phase<0) {
        if (options.size()<single.size() || options.substr(options.size()-single.size())!=single)
            throw std::invalid_argument("cut bench requires :plain or :s0 through :s7");
        options.remove_suffix(single.size());
    }
    constexpr bool plain=true;
#else
    const bool plain=options.size()>=single.size() && options.substr(options.size()-single.size())==single;
    if (plain) options.remove_suffix(single.size());
#endif
    constexpr std::string_view wave=":timeline";
    const bool timeline=options.size()>=wave.size() && options.substr(options.size()-wave.size())==wave;
    if (timeline) options.remove_suffix(wave.size());
    constexpr std::string_view suffix=":trace";
    const bool trace=options.size()>=suffix.size() &&
                     options.substr(options.size()-suffix.size())==suffix;
    if (trace) options.remove_suffix(suffix.size());
    const auto delimiter=options.find(':');
    const auto exchange=options.substr(0,delimiter);
    const bool compact=exchange=="direct-compact";
    const auto mode=compact ? MixedExchange::direct : parse_mixed_exchange(exchange);
    if (wide_family(mode) && !mixed_wide_available())
        throw std::runtime_error(std::string(exchange)+" benchmark requires an AVX2 build and CPU");
    const int poll_rows=delimiter==options.npos ? 0 : parse<int>(options.substr(delimiter+1));
    if (plain && (profile_first || timeline || trace || team.ranks!=4 || !direct_protocol(mode)))
        throw std::invalid_argument("plain requires direct, four ranks and profile_first=0");
#ifdef HEAT2D_CUT_PROBE
    if (!wide_family(mode) || n!=256 || poll_rows!=16 || name.substr(0,sep)!="DRNR")
        throw std::invalid_argument("cut bench requires the wide DRNR 256 family, K=16");
#ifdef HEAT2D_ARRIVAL_PROBE
    if (!fixed_split(mode) || team.threads!=2)
        throw std::invalid_argument("arrival probe requires a two-thread fixed split");
#ifdef HEAT2D_ONSET_PROBE
    if (!ordered_pair(mode) && mode!=MixedExchange::direct_i8_o8_pair)
        throw std::invalid_argument("onset probe requires the symmetric 8/8 pair gate");
#endif
#endif
    common_clock(team);
#endif
    if (timeline) {
        if (team.ranks!=4 || !direct_protocol(mode) || trace)
            throw std::invalid_argument("timeline requires 4 ranks with a direct protocol");
        common_clock(team);
    }
    const double dx=1.0/n, dt=dx*dx/8;
    std::optional<Field> seed, expected, result;
    if (!team.rank) {
        seed.emplace(bench::initial(n));
        expected=*seed;
        result.emplace(n+1,n+1);
        advance_mixed(*expected,steps,1,1,dt,dx,dx,bc);
    }
    MixedSlab slab(n+1,n+1);
    auto advance=[&](int count, MixedProfile* probe) {
        advance_mixed_hybrid(slab,count,1,1,dt,dx,dx,bc,team.threads,probe,mode,poll_rows,compact);
    };
    auto scatter=[&] { slab.scatter(seed ? &*seed : nullptr); };
    scatter();
    advance(8,nullptr);
    MixedProfile profile;
    profile.trace_threads=trace || timeline;
    profile.trace_steps=timeline;
    if (timeline) profile.timeline.reserve(team.threads*steps);
    auto trial=[&](MixedProfile* probe) {
        placement(team,false);
        MPI_Barrier(MPI_COMM_WORLD);
        const double first=MPI_Wtime();
        scatter();
        MPI_Barrier(MPI_COMM_WORLD);
        const double start=MPI_Wtime();
        advance(steps,probe);
        const double stop=MPI_Wtime();
        slab.gather(result ? &*result : nullptr);
        const double local[2]{stop-start,MPI_Wtime()-first};
        double longest[2]{};
        MPI_Reduce(local,longest,2,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
        Trial t{longest[0],longest[1]};
        if (!team.rank) {
            t.current=max_difference(*result,*expected);
            result->swap_buffers();
            expected->swap_buffers();
            t.previous=max_difference(*result,*expected);
            result->swap_buffers();
            expected->swap_buffers();
            if (!(t.current<=1e-12 && t.previous<=1e-12 && t.total>=t.advance && t.advance>0))
                throw std::runtime_error("invalid advancement or two-layer error");
        }
        return t;
    };
    if (plain) {
#ifdef HEAT2D_CUT_PROBE
        std::fill_n(bench::cut_rows,2*steps,MixedStepTrace{});
        bench::cut_phase=phase;
#endif
        const Trial t=trial(nullptr);
        placement(team,false);
        if (!team.rank)
            std::cout << "plain," << name << ',' << t.advance << ',' << t.total << ','
                      << t.current << ',' << t.previous << '\n';
#ifdef HEAT2D_CUT_PROBE
        bench::cut_phase=-1;
        if (phase>=0) dump_steps(team,bench::cut_rows,phase);
#endif
        return;
    }
    Trial main, diag;
    if (profile_first) { diag=trial(&profile); main=trial(nullptr); }
    else { main=trial(nullptr); diag=trial(&profile); }
    placement(team,false);

    // Gather per-thread totals only after both independent timed solves.
    constexpr int fields=20;
    std::array<double,cores*fields> data{}, all{};
    for (int t=0; t<team.threads; ++t) {
        const auto& w=profile.workers.at(t);
        double* v=data.data()+t*fields;
        v[0]=w.first;
        v[1]=w.rows;
        v[2]=w.exchange_s;
        v[3]=w.compute_s;
        v[4]=w.halo_wait_s;
        v[5]=w.step_wait_s;
        v[6]=w.post_s;
        v[7]=w.wait_s;
        v[8]=w.test_s;
        v[9]=static_cast<double>(w.test_calls);
        v[10]=static_cast<double>(w.test_done);
        v[11]=static_cast<double>(w.test_sweeps);
        v[12]=w.recv_wait_s;
        v[13]=w.send_wait_s;
        v[14]=w.independent_rows;
        v[15]=w.edge_rows;
        v[16]=w.loop_s;
        v[17]=w.cpu_s;
        v[18]=static_cast<double>(w.involuntary);
        v[19]=static_cast<double>(w.voluntary);
    }
    const int count=fields*team.threads;
    MPI_Gather(data.data(),count,MPI_DOUBLE,all.data(),count,MPI_DOUBLE,0,MPI_COMM_WORLD);
    if (!team.rank) {
        std::cout << "case," << team.ranks << ',' << team.threads << ',' << n << ',' << steps
                  << ',' << name << ',' << profile_first << ',' << main.advance << ',' << main.total
                  << ',' << diag.advance << ',' << main.current << ',' << main.previous
                  << ',' << diag.current << ',' << diag.previous << '\n';
        for (int i=0; i<cores; ++i) {
            std::cout << "worker," << i/team.threads << ',' << i%team.threads << ',' << team.cpus[i];
            const int printed=trace || timeline ? fields : (sep==name.npos ? 6 : (delimiter==options.npos ? 8 : 12));
            for (int j=0; j<printed; ++j) std::cout << ',' << all[i*fields+j];
            std::cout << '\n';
        }
    }
    if (timeline) {
        if (profile.timeline.size()!=2*steps) throw std::runtime_error("bad timeline size");
        dump_steps(team,profile.timeline.data());
    }
}
} // namespace

int main(int argc, char** argv)
{
    if (!init_funneled(&argc,&argv)) return 1;
    Team team{};
    MPI_Comm_rank(MPI_COMM_WORLD,&team.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&team.ranks);
    try {
        if (argc<11 || cores%team.ranks!=0)
            throw std::invalid_argument("expected profile_first, 8 CPUs and N:layout cases");
        team.threads=cores/team.ranks;
        const int order=parse<int>(argv[1]);
        if (order!=0 && order!=1) throw std::invalid_argument("expected 0 or 1");
        bench::parse_cpus(team,argv+2);
        std::cout << std::setprecision(17);
        placement(team,true);
        for (int i=10; i<argc; ++i) {
            const std::string_view arg=argv[i];
            const auto pos=arg.find(':');
            if (pos==arg.npos) throw std::invalid_argument("expected N:layout");
            sample(team,parse<int>(arg.substr(0,pos)),arg.substr(pos+1),order==1);
        }
    } catch (const std::exception& e) {
        std::cerr << "rank " << team.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
