#include "heat2d/mixed_hybrid.hpp"
#include "mixed_slab.hpp"
#include "mpi_halo.hpp"
#ifdef HEAT2D_CPU_PROBE
#include "../tools/mixed_cpu_probe.hpp"
#endif
#ifdef HEAT2D_CUT_PROBE
#include "../tools/mixed_cut_probe.hpp"
#endif
#include <algorithm>
#include <atomic>
#include <type_traits>
#ifdef HEAT2D_BARRIER_PROBE
#include "../tests/mixed_barrier_probe.hpp"
#endif
#include <chrono>
#include <omp.h>
#include <utility>
#ifdef __linux__
#include <sys/resource.h>
#include <time.h>
#endif

namespace heat2d::distributed {
bool mixed_wide_available()
{
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)
    return __builtin_cpu_supports("avx2");
#else
    return false;
#endif
}

MixedExchange parse_mixed_exchange(std::string_view name)
{
    if (name=="blocking") return MixedExchange::blocking;
    if (name=="split") return MixedExchange::split;
    if (name=="overlap") return MixedExchange::overlap;
    if (name=="poll") return MixedExchange::poll;
    if (name=="limited") return MixedExchange::limited;
    if (name=="recv") return MixedExchange::recv;
    if (name=="some") return MixedExchange::some;
    if (name=="staged") return MixedExchange::staged;
    if (name=="direct") return MixedExchange::direct;
    if (name=="direct-wide") return MixedExchange::direct_wide;
    if (name=="direct-cut") return MixedExchange::direct_cut;
    if (name=="direct-face") return MixedExchange::direct_face;
    if (name=="direct-tuned") return MixedExchange::direct_tuned;
    if (name=="direct-balance") return MixedExchange::direct_balance;
    if (name=="direct-pair") return MixedExchange::direct_pair;
    if (name=="shift") return MixedExchange::shift;
    if (name=="direct-i8-o8-pair-in") return MixedExchange::direct_i8_o8_pair_in;
    if (name=="direct-i8-o8-pair-out") return MixedExchange::direct_i8_o8_pair_out;
    if (name=="direct-i8-o8-pair-down") return MixedExchange::direct_i8_o8_pair_down;
    if (name=="direct-i8-o8-pair") return MixedExchange::direct_i8_o8_pair;
    if (name=="direct-i8-o8-4-pair") return MixedExchange::direct_i8_o8_4_pair;
    if (name=="direct-i8-o8-4") return MixedExchange::direct_i8_o8_4;
    if (name.size()==12 && name.substr(0,8)=="direct-i" && name.substr(9,2)=="-o") {
        constexpr std::string_view digits="048";
        const auto i=digits.find(name[8]), o=digits.find(name[11]);
        if (i!=digits.npos && o!=digits.npos)
            return static_cast<MixedExchange>(static_cast<int>(MixedExchange::direct_i0_o0)+3*i+o);
    }
    throw std::invalid_argument("expected blocking, split, overlap, poll, limited, recv, some, staged, direct, direct-wide, direct-cut, direct-face, direct-tuned, direct-balance, direct-i{0,4,8}-o{0,4,8}, direct-i8-o8-4, direct-i8-o8-pair[-in|-out|-down], direct-i8-o8-4-pair, direct-pair or shift");
}

namespace {
#ifdef __linux__
// Two snapshots per diagnostic, never sampled inside the time-step loop.
struct ThreadSample {
    timespec cpu{};
    rusage usage{};
    double wall=0;
    bool valid=false;

    void read()
    {
        valid=getrusage(RUSAGE_THREAD,&usage)==0 &&
              clock_gettime(CLOCK_THREAD_CPUTIME_ID,&cpu)==0;
        wall=omp_get_wtime();
    }
    void record(MixedWorker& w) const
    {
        ThreadSample end;
        end.read();
        if (!valid || !end.valid) return; // the trace validator rejects zero loop time
        w.loop_s=end.wall-wall;
        w.cpu_s=(end.cpu.tv_sec-cpu.tv_sec)+(end.cpu.tv_nsec-cpu.tv_nsec)*1e-9;
        w.involuntary=end.usage.ru_nivcsw-usage.ru_nivcsw;
        w.voluntary=end.usage.ru_nvcsw-usage.ru_nvcsw;
    }
};
#endif

std::uint64_t stamp()
{
#ifdef __linux__
    timespec ts{};
    if (clock_gettime(CLOCK_MONOTONIC,&ts)!=0) return 0; // rejected on replay
    return static_cast<std::uint64_t>(ts.tv_sec)*1000000000ULL+ts.tv_nsec;
#else
    using namespace std::chrono;
    return duration_cast<nanoseconds>(steady_clock::now().time_since_epoch()).count();
#endif
}

void finish(Requests& requests)
{
    MPI_Waitall(static_cast<int>(requests.size()),requests.data(),MPI_STATUSES_IGNORE);
}

// post_halos always receives down/up before sending. Only check requests
// to real neighbors. Waitall still owns all four slots, including sends
// skipped by recv and slots retired by an earlier check.
template<MixedExchange mode, bool measure, bool once, class Rows>
void poll_work(Requests& requests, const Partition& part, int first, int end,
               int interval, const Rows& rows, MixedWorker& stats, [[maybe_unused]] int step)
{
    const bool down=part.down!=MPI_PROC_NULL, up=part.up!=MPI_PROC_NULL;
    bool active[4]{down,up,up,down};
    const int slots=down && up ? 4 : 2;
    int remaining=slots;
    if constexpr (mode==MixedExchange::some) {
        // A contiguous view without copying handles. The last rank uses
        // [1,2]. On the first rank pack [0,3] into [0,1] once per step.
        if (!up && end-first>interval) std::swap(requests[1],requests[3]);
    }
    bool pending=true;
    double start=0;
    if constexpr (measure) start=omp_get_wtime();
    // Strict inequality leaves useful work after each check. Subtract first
    // to avoid signed overflow for an interval as large as INT_MAX.
    while (pending && end-first>interval) {
        rows(first,first+interval);
        first+=interval;
#ifdef HEAT2D_ONSET_PROBE
        if (bench::cut_sample(0,step)) bench::posting[step][2]=stamp();
#endif
        if constexpr (measure) {
            const double now=omp_get_wtime();
            stats.compute_s+=now-start;
            start=now;
            ++stats.test_sweeps;
        }
        if constexpr (mode==MixedExchange::some) {
            int indices[4], completed=0;
            MPI_Testsome(slots,requests.data()+(down ? 0 : 1),&completed,indices,
                         MPI_STATUSES_IGNORE);
            // Completed nonpersistent handles become MPI_REQUEST_NULL.
            // Zero means try again later. MPI_UNDEFINED means none active.
            if (completed==MPI_UNDEFINED) remaining=0;
            else remaining-=completed;
            pending=remaining>0;
            if constexpr (measure) {
                ++stats.test_calls;
                if (completed>0) stats.test_done+=completed;
            }
        } else {
            pending=false;
            constexpr int count=polls_receives(mode) ? 2 : 4;
            for (int i=0; i<count; ++i) {
                if (!active[i]) continue;
                int done=0;
                MPI_Test(&requests[i],&done,MPI_STATUS_IGNORE);
                active[i]=!done;
                pending |= !done;
                if constexpr (measure) {
                    ++stats.test_calls;
                    if (done) ++stats.test_done;
                }
            }
#ifdef HEAT2D_ARRIVAL_PROBE
            // Only the primary writes this record. Observe the whole receive
            // sweep without retesting requests or touching the halo.
            if constexpr (once && !measure) {
                if (bench::cut_sample(0,step)) {
                    const auto mask=unsigned(down && !active[0])+2u*unsigned(up && !active[1]);
                    bench::poll_samples[step]={stamp(),mask};
                }
            }
#endif
            if constexpr (once || mode==MixedExchange::limited) pending=false;
        }
        if constexpr (measure) {
            const double now=omp_get_wtime();
            stats.test_s+=now-start;
            start=now;
        }
    }
    rows(first,end);
    if constexpr (measure) stats.compute_s+=omp_get_wtime()-start;
}

int valid_team(int threads)
{
    int valid = omp_get_num_threads()==threads;
    MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
    return valid;
}

// Exactly two participants, no explicit tasks, monotone step IDs starting at
// one. Each thread publishes its reads AND writes before its peer can reuse
// either buffer. A fast peer may already have published the next generation.
struct PairGate {
    struct alignas(64) Slot { std::atomic<int> done{0}; };
    Slot slot[2];
    void wait(int id, int generation)
    {
        slot[id].done.store(generation,std::memory_order_release);
        while (slot[1-id].done.load(std::memory_order_acquire)<generation) {
#if defined(__i386__) || defined(__x86_64__)
            __builtin_ia32_pause();
#endif
        }
    }
};
struct NoGate {};

// One long-lived team per advance. The uninstrumented specialization has
// no clock reads in the step loop. All MPI calls stay on the initial thread.
template<MixedExchange mode, bool measure, bool compact, bool once, bool pair>
int advance_team(const SlabUpdate& s, int steps, int threads, MixedProfile* profile,
                 int poll_rows, int quota, bool down_first)
{
    double* old = s.local.exchange_data();
    double* next = s.local.next();
    int valid = 0;
    std::conditional_t<pair,PairGate,NoGate> gate{};
    #pragma omp parallel num_threads(threads) default(none) shared(s,valid,profile,gate) \
                         firstprivate(old,next,threads,steps,poll_rows,quota,down_first)
    {
        #pragma omp master
        {
            valid = valid_team(threads);
            if (valid) s.kernel.project(old+s.cols,s.cols,s.first,s.part.owned,s.rows);
        }
        #pragma omp barrier
        if (valid) {
            const int id = omp_get_thread_num();
            const int base = s.part.owned/threads, extra = s.part.owned%threads;
            const int first = id*base + std::min(id,extra);
            const int count = base + (id<extra);
            const int end = first + count;
            // Only a real neighbor can make an endpoint depend on a ghost.
            // A single owned row touching BOTH neighbors is deferred once.
            const int leading=s.first>0;
            const int trailing=s.part.owned>leading && s.first+s.part.owned<s.rows;
            const int interior_end=s.part.owned-trailing;
            const int lo=first+(count && first==0 && leading);
            const int hi=end-(lo<end && end==s.part.owned && trailing);
            // Move only the tail of thread zero's independent range. Keep
            // the original block boundaries for accounting and edge ownership.
            const int primary_count=base+(extra>0);
            // With two threads a block of at least four primary rows
            // has at most one leading halo row and no trailing halo row.
            // Both threads must compute the SAME transfer from this count.
            int transfer=0;
            if constexpr (once) {
                if (threads==2) transfer=std::min(quota,primary_count/4);
            } else if constexpr (mode==MixedExchange::shift) {
                if (threads>1) transfer=std::min(4,primary_count/8);
            } else if constexpr (mode==MixedExchange::direct_balance) {
                if (threads==2) transfer=std::min(8,primary_count/4);
            }
            const int begin_work=lo-(id==1 ? transfer : 0);
            const int end_work=hi-(id==0 ? transfer : 0);
            MixedWorker stats{s.first+first,count};
            if constexpr (measure) {
                stats.independent_rows=end_work-begin_work;
                stats.edge_rows=primary_edges(mode) ? (id==0 ? leading+trailing : 0)
                                                    : count-(hi-lo);
            }
            // Select kernels at compile time. The two factors never change
            // when a row becomes readable or which thread owns it.
            const auto sweep = [&](int begin, int stop, auto independent) {
                constexpr bool wide = wide_cuts(mode) ||
                    (decltype(independent)::value && wide_family(mode));
                constexpr bool faces = compact || compact_faces(mode);
                for (int j=begin; j<stop; ++j) {
                    const auto offset=static_cast<std::size_t>(j+1)*s.cols;
                    if constexpr (faces && wide)
                        s.kernel.row_tuned(old+offset,next+offset,s.cols,s.first+j,s.rows);
                    else if constexpr (wide)
                        s.kernel.row_wide(old+offset,next+offset,s.cols,s.first+j,s.rows);
                    else if constexpr (faces)
                        s.kernel.row_compact(old+offset,next+offset,s.cols,s.first+j,s.rows);
                    else
                        s.kernel.row(old+offset,next+offset,s.cols,s.first+j,s.rows);
                }
            };
            const auto rows = [&](int begin, int stop) {
                sweep(begin,stop,std::false_type{});
            };
#ifdef __linux__
            [[maybe_unused]] ThreadSample sample;
            if constexpr (measure) if (profile->trace_threads) sample.read();
#endif
            MixedStepTrace* trace=nullptr;
            if constexpr (measure && direct_protocol(mode)) {
                if (!profile->timeline.empty())
                    trace=profile->timeline.data()+static_cast<std::size_t>(id)*steps;
            }
            for (int step=0; step<steps; ++step) {
#ifdef HEAT2D_CUT_PROBE
                if constexpr (!measure && wide_family(mode))
                    trace=bench::cut_sample(id,step);
#endif
#ifdef HEAT2D_ONSET_PROBE
                if (trace) bench::begin_window(id,step);
#endif
                if (trace) trace[step].begin_ns=stamp();
                double start=0;
                if (s.ranks>1) {
                    Requests requests;
                    if (id==0) {
                        if constexpr (measure) start=omp_get_wtime();
                        if constexpr (mode==MixedExchange::blocking) {
                            exchange(old,s.cols,s.part);
                            if constexpr (measure) stats.wait_s += omp_get_wtime()-start;
                        } else {
#ifdef HEAT2D_ONSET_PROBE
                            post_halos(old,s.cols,s.part,requests,down_first,[&](int which) {
                                if (trace) bench::mark_post(step,which,stamp());
                            });
#else
                            post_halos(old,s.cols,s.part,requests,once && pair && down_first);
#endif
                            if (trace) trace[step].posted_ns=stamp();
                            if constexpr (measure) stats.post_s += omp_get_wtime()-start;
                        }
                    }
                    if constexpr (mode==MixedExchange::overlap || uses_polling(mode)) {
                        const auto independent = [&](int begin, int stop) {
                            const auto compute = [&] {
                                sweep(begin,stop,std::true_type{});
                            };
#ifdef HEAT2D_CPU_PROBE
                            if constexpr (mode==MixedExchange::direct || wide_family(mode))
                                bench::observe(id,step,begin,stop,compute);
                            else
#endif
                                compute();
                        };
                        // No entry barrier: non-primary threads may start
                        // before the post, reading only owned, immutable rows.
                        if (uses_polling(mode) && id==0) {
                            const double before=stats.test_s;
                            poll_work<mode,measure,once>(requests,s.part,begin_work,end_work,poll_rows,independent,stats,step);
                            if (trace) trace[step].test_ns=static_cast<std::uint64_t>(
                                (stats.test_s-before)*1e9+0.5);
                        } else {
                            if constexpr (measure) start=omp_get_wtime();
                            independent(begin_work,end_work);
                            if constexpr (measure) stats.compute_s += omp_get_wtime()-start;
                        }
                    }
                    if constexpr (separates_waits(mode)) {
                        if (id==0) {
                            if constexpr (measure) start=omp_get_wtime();
                            if (trace) trace[step].ready_ns=stamp();
                            MPI_Waitall(2,requests.data(),MPI_STATUSES_IGNORE);
                            if (trace) trace[step].received_ns=stamp();
                            if constexpr (measure) {
                                const double now=omp_get_wtime();
                                stats.recv_wait_s+=now-start;
                                start=now;
                            }
                            if constexpr (primary_edges(mode)) {
                                // No other thread touches the incoming ghosts.
                                // Writes target next, leaving all sends intact.
                                rows(0,leading);
                                rows(interior_end,s.part.owned);
                                if constexpr (measure) {
                                    const double now=omp_get_wtime();
                                    stats.compute_s+=now-start;
                                    start=now;
                                }
                            }
                            if (trace) trace[step].edges_ns=stamp();
                            MPI_Waitall(2,requests.data()+2,MPI_STATUSES_IGNORE);
                            if (trace) trace[step].sent_ns=stamp();
                            if constexpr (measure) stats.send_wait_s+=omp_get_wtime()-start;
                        }
                    } else if constexpr (mode!=MixedExchange::blocking) {
                        if (id==0) {
                            if constexpr (measure) start=omp_get_wtime();
                            finish(requests);
                            if constexpr (measure) stats.wait_s += omp_get_wtime()-start;
                        }
                    }
                    if (!primary_edges(mode) && threads>1) {
                        if constexpr (measure) start=omp_get_wtime();
                        #pragma omp barrier
                        if constexpr (measure) stats.halo_wait_s += omp_get_wtime()-start;
                    }
                }
                if constexpr (!primary_edges(mode)) {
                    if constexpr (measure) start=omp_get_wtime();
                    if constexpr (mode==MixedExchange::blocking) {
                        rows(first,end);
                    } else {
                        if constexpr (mode==MixedExchange::split) rows(begin_work,end_work);
                        rows(first,lo);
                        rows(hi,end);
                    }
                    if constexpr (measure) stats.compute_s += omp_get_wtime()-start;
                }
#ifdef HEAT2D_BARRIER_PROBE
                if (trace) barrier_probe(s.first,s.part.owned,s.rows,id,step,false);
#endif
                if (trace) trace[step].arrive_ns=stamp();
                if (threads>1) {
                    // No thread may send its next boundary row until the
                    // entire new time level (including side walls) is ready.
                    if constexpr (measure) start=omp_get_wtime();
                    if constexpr (pair) {
                        gate.wait(id,step+1);
                    } else {
                        #pragma omp barrier
                    }
#ifdef HEAT2D_BARRIER_PROBE
                    if (trace) barrier_probe(s.first,s.part.owned,s.rows,id,step,true);
#endif
                    if constexpr (measure) stats.step_wait_s += omp_get_wtime()-start;
                }
                if (trace) trace[step].leave_ns=stamp();
#ifdef HEAT2D_ONSET_PROBE
                if (trace) bench::end_window(id,step);
#endif
                std::swap(old,next);
            }
            if constexpr (measure) {
#ifdef __linux__
                if (profile->trace_threads) sample.record(stats);
#endif
                if constexpr (separates_waits(mode)) stats.wait_s=stats.recv_wait_s+stats.send_wait_s;
                stats.exchange_s=stats.post_s+stats.test_s+stats.wait_s;
                profile->workers[id]=stats;
            }
        }
    }
    if (!valid) throw std::runtime_error("OpenMP team smaller than requested on at least one rank");
    if (steps%2) s.local.swap_buffers();
    return threads;
}

template<MixedExchange mode, bool compact=false, bool once=false,
         bool pair=(mode==MixedExchange::direct_pair)>
int run(const SlabUpdate& s, int steps, int threads, MixedProfile* profile, int poll_rows,
        int quota=0, bool down_first=false)
{
    if (profile) return advance_team<mode,true,compact,once,pair>(s,steps,threads,profile,poll_rows,quota,down_first);
    return advance_team<mode,false,compact,once,pair>(s,steps,threads,nullptr,poll_rows,quota,down_first);
}
} // namespace

int advance_mixed_hybrid(MixedSlab& slab, int steps, double alpha, double k, double dt,
                         double dx, double dy, Mixed bc, int threads, MixedProfile* profile,
                         MixedExchange mode, int poll_rows, bool compact_walls)
{
    int level=0, main_thread=0;
    MPI_Query_thread(&level);
    MPI_Is_thread_main(&main_thread);
    if (level<MPI_THREAD_FUNNELED || !main_thread || omp_in_parallel())
        throw std::logic_error("use MPI_THREAD_FUNNELED on the initial thread outside OpenMP");
    const auto s=SlabAccess::prepare(slab,steps,alpha,k,dt,dx,dy,bc,threads,static_cast<int>(mode),
                                     poll_rows,compact_walls);
    if (threads<=0) throw std::invalid_argument("expected a positive thread count");
    if (uses_polling(mode) ? poll_rows<=0 : poll_rows!=0)
        throw std::invalid_argument("specify a positive row interval only for a polling mode");
    if (compact_walls && mode!=MixedExchange::direct)
        throw std::invalid_argument("compact walls require direct exchange");
    if (profile) {
        profile->workers.resize(threads);
        profile->timeline.clear();
        if (profile->trace_steps && direct_protocol(mode) && s.ranks>1)
            profile->timeline.resize(static_cast<std::size_t>(threads)*steps);
    }
    if (compact_walls) {
        if (s.ranks==1) return run<MixedExchange::blocking,true>(s,steps,threads,profile,poll_rows);
        return run<MixedExchange::direct,true>(s,steps,threads,profile,poll_rows);
    }
    // Fixed allocations share one hot loop per gate. Resolve the rank class only
    // after all ranks have agreed on the complete (inner,outer) policy.
    if (fixed_split(mode)) {
        if (s.ranks==1) return run<MixedExchange::blocking>(s,steps,threads,profile,poll_rows);
        const bool inner=s.first>0 && s.first+s.part.owned<s.rows;
        const int quota=split_rows(mode,inner,s.first+s.part.owned==s.rows);
        if (threads==2 && pair_split(mode)) {
            // Only ranks 1 and 2 have a choice. All four orderings
            // share the same compiled kernel, quota and polling point.
            const bool down_first=s.ranks==4 && inner &&
                (mode==MixedExchange::direct_i8_o8_pair_down ||
                 (mode==MixedExchange::direct_i8_o8_pair_in && s.part.up==0) ||
                 (mode==MixedExchange::direct_i8_o8_pair_out && s.part.down==3));
            if (mixed_wide_available())
                return run<MixedExchange::direct_tuned,false,true,true>(s,steps,threads,profile,poll_rows,quota,down_first);
            return run<MixedExchange::direct,false,true,true>(s,steps,threads,profile,poll_rows,quota,down_first);
        }
        if (mixed_wide_available())
            return run<MixedExchange::direct_tuned,false,true>(s,steps,threads,profile,poll_rows,quota);
        return run<MixedExchange::direct,false,true>(s,steps,threads,profile,poll_rows,quota);
    }
    // A single rank has neither active requests nor a deferred boundary.
    switch (mode) {
    case MixedExchange::staged:
        if (s.ranks>1) return run<MixedExchange::staged>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::direct_balance:
    case MixedExchange::direct_face:
    case MixedExchange::direct_cut:
    case MixedExchange::direct_tuned:
    case MixedExchange::direct_wide:
        if (s.ranks>1 && mixed_wide_available()) {
            if (mode==MixedExchange::direct_balance) {
                if (threads==2)
                    return run<MixedExchange::direct_balance>(s,steps,threads,profile,poll_rows);
                return run<MixedExchange::direct_tuned>(s,steps,threads,profile,poll_rows);
            }
            if (mode==MixedExchange::direct_cut)
                return run<MixedExchange::direct_cut>(s,steps,threads,profile,poll_rows);
            if (mode==MixedExchange::direct_face)
                return run<MixedExchange::direct_face>(s,steps,threads,profile,poll_rows);
            if (mode==MixedExchange::direct_tuned)
                return run<MixedExchange::direct_tuned>(s,steps,threads,profile,poll_rows);
            return run<MixedExchange::direct_wide>(s,steps,threads,profile,poll_rows);
        }
        if (s.ranks>1) return run<MixedExchange::direct>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::direct_pair:
        if (threads==2 && s.ranks>1)
            return run<MixedExchange::direct_pair>(s,steps,threads,profile,poll_rows);
        [[fallthrough]];
    case MixedExchange::direct:
        if (s.ranks>1) return run<MixedExchange::direct>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::shift:
        if (s.ranks>1) return run<MixedExchange::shift>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::limited:
        if (s.ranks>1) return run<MixedExchange::limited>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::recv:
        if (s.ranks>1) return run<MixedExchange::recv>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::some:
        if (s.ranks>1) return run<MixedExchange::some>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::poll:
        if (s.ranks>1) return run<MixedExchange::poll>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::overlap:
        if (s.ranks>1) return run<MixedExchange::overlap>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::split:
        if (s.ranks>1) return run<MixedExchange::split>(s,steps,threads,profile,poll_rows);
        break;
    case MixedExchange::blocking:
        break;
    default:
        throw std::invalid_argument("invalid mixed exchange mode");
    }
    return run<MixedExchange::blocking>(s,steps,threads,profile,poll_rows);
}
} // namespace heat2d::distributed
