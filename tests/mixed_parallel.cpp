#include "mixed_heat.hpp"
#include "heat2d/solver.hpp"
#if defined(HEAT2D_TEST_MPI) || defined(HEAT2D_TEST_HYBRID)
#define HEAT2D_TEST_SLAB
#include "heat2d/mixed_mpi.hpp"
#include <mpi.h>
#ifdef HEAT2D_TEST_HYBRID
#include "heat2d/mixed_hybrid.hpp"
#include <omp.h>
#include "../tools/mixed_cases.hpp"
#ifdef __linux__
#include "../tools/mixed_placement.hpp"
#endif
#endif
#elif defined(HEAT2D_TEST_OMP)
#include "heat2d/mixed_omp.hpp"
#include <omp.h>
#else
#error "Select the MPI, OpenMP or hybrid test backend"
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iterator>
#include <iostream>
#include <limits>

namespace {
using namespace mixed_test;
int rank=0, workers=1;
#ifdef HEAT2D_TEST_HYBRID
int threads=1;
using distributed::MixedExchange;
struct ExchangeCase {
    MixedExchange mode, mismatch;
    const char* name;
    int poll_rows=0;
    bool compact_walls=false;
};
constexpr ExchangeCase exchanges[] = {
    {MixedExchange::blocking, MixedExchange::split, "blocking"},
    {MixedExchange::split, MixedExchange::overlap, "split"},
    {MixedExchange::overlap, MixedExchange::blocking, "overlap"},
    {MixedExchange::poll, MixedExchange::overlap, "poll", 1},
    {MixedExchange::limited, MixedExchange::poll, "limited", 1},
    {MixedExchange::recv, MixedExchange::limited, "recv", 1},
    {MixedExchange::some, MixedExchange::recv, "some", 1},
    {MixedExchange::staged, MixedExchange::recv, "staged", 1},
    {MixedExchange::direct, MixedExchange::staged, "direct", 1},
    {MixedExchange::direct, MixedExchange::staged, "direct-compact", 1, true},
    {MixedExchange::direct_wide, MixedExchange::direct, "direct-wide", 1},
    {MixedExchange::direct_cut, MixedExchange::direct_wide, "direct-cut", 1},
    {MixedExchange::direct_face, MixedExchange::direct_wide, "direct-face", 1},
    {MixedExchange::direct_tuned, MixedExchange::direct_wide, "direct-tuned", 1},
    {MixedExchange::direct_balance, MixedExchange::direct_tuned, "direct-balance", 1},
    {MixedExchange::direct_i0_o0, MixedExchange::direct_i0_o4, "direct-i0-o0", 1},
    {MixedExchange::direct_i0_o4, MixedExchange::direct_i0_o8, "direct-i0-o4", 1},
    {MixedExchange::direct_i0_o8, MixedExchange::direct_i4_o0, "direct-i0-o8", 1},
    {MixedExchange::direct_i4_o0, MixedExchange::direct_i4_o4, "direct-i4-o0", 1},
    {MixedExchange::direct_i4_o4, MixedExchange::direct_i4_o8, "direct-i4-o4", 1},
    {MixedExchange::direct_i4_o8, MixedExchange::direct_i8_o0, "direct-i4-o8", 1},
    {MixedExchange::direct_i8_o0, MixedExchange::direct_i8_o4, "direct-i8-o0", 1},
    {MixedExchange::direct_i8_o4, MixedExchange::direct_i8_o8, "direct-i8-o4", 1},
    {MixedExchange::direct_i8_o8, MixedExchange::direct_i0_o0, "direct-i8-o8", 1},
    {MixedExchange::direct_i8_o8_4, MixedExchange::direct_i8_o8, "direct-i8-o8-4", 1},
    {MixedExchange::direct_i8_o8_pair, MixedExchange::direct_i8_o8, "direct-i8-o8-pair", 1},
    {MixedExchange::direct_i8_o8_pair_in, MixedExchange::direct_i8_o8_pair, "direct-i8-o8-pair-in", 1},
    {MixedExchange::direct_i8_o8_pair_out, MixedExchange::direct_i8_o8_pair, "direct-i8-o8-pair-out", 1},
    {MixedExchange::direct_i8_o8_pair_down, MixedExchange::direct_i8_o8_pair, "direct-i8-o8-pair-down", 1},
    {MixedExchange::direct_i8_o8_4_pair, MixedExchange::direct_i8_o8_4, "direct-i8-o8-4-pair", 1},
    {MixedExchange::direct_pair, MixedExchange::direct, "direct-pair", 1},
    {MixedExchange::shift, MixedExchange::direct, "shift", 1}
};
ExchangeCase current=exchanges[0];

// Test executable only. Count API calls independently of the implementation's
// counters. Equal counts can mask a swapped real send and MPI_PROC_NULL at
// the ends, so identify scalar slots by their posting addresses and peers.
// Never infer the peer from an opaque MPI_Request handle value.
struct Probe {
    MPI_Request* eligible[4]{};
    MPI_Request* slots[4]{};
    int posted=0, real=0, finished=0;
    bool waiting_send=false;
    std::uint64_t calls=0, done=0;
    bool enabled=false, valid=true, audit=false;
    int step_calls=0, extra=0;

    void post(MPI_Request* slot, int peer, int tag, bool receive)
    {
        if (!enabled) return;
        if (posted==4 || receive!=(posted<2)) {
            valid=false;
            return;
        }
        // Derive the wire order independently of the solver. Check both
        // directions even at the ends, where one peer is MPI_PROC_NULL.
        const int up=rank ? rank-1 : MPI_PROC_NULL;
        const int down=rank+1<workers ? rank+1 : MPI_PROC_NULL;
        const bool down_first=workers==4 && threads==2 && (rank==1 || rank==2) &&
            (current.mode==MixedExchange::direct_i8_o8_pair_down ||
             (rank==1 && current.mode==MixedExchange::direct_i8_o8_pair_in) ||
             (rank==2 && current.mode==MixedExchange::direct_i8_o8_pair_out));
        const bool toward_down=receive ? posted==0 : (posted==2)==down_first;
        if (peer!=(toward_down ? down : up) || tag!=(receive==toward_down ? 0 : 1))
            valid=false;
        slots[posted]=slot;
        const bool neighbor=peer!=MPI_PROC_NULL;
        real+=neighbor;
        eligible[posted++]=neighbor && (receive || !polls_receives(current.mode))
            ? slot : nullptr;
    }

    void wait(int n, MPI_Request* req)
    {
        if (!enabled) return;
        const bool separate=separates_waits(current.mode);
        // These are posting addresses even if MPI_Test cleared a receive.
        // The second group must be the sends from the very same step.
        if (posted!=4 || n!=(separate ? 2 : 4) || req!=slots[waiting_send ? 2 : 0])
            valid=false;
        if (separate && !waiting_send) {
            if (audit) {
                // Every real receive must have been checked once before
                // the receive Waitall. Only legacy rank zero can try twice.
                const bool again=current.mode==MixedExchange::direct_tuned && rank==0;
                if (real/2!=1+(rank==1 || rank==2) || step_calls<real/2 ||
                    step_calls>real/2+int(again)) valid=false;
                if (fixed_split(current.mode) && (eligible[0] || eligible[1])) valid=false;
                extra+=step_calls-real/2;
                step_calls=0;
            }
            waiting_send=true;
        } else {
            waiting_send=false;
            posted=real=0;
            ++finished;
        }
    }
};
Probe probe;
} // namespace

extern "C" int MPI_Irecv(void* buf, int count, MPI_Datatype type, int src,
                         int tag, MPI_Comm comm, MPI_Request* req)
{
    probe.post(req,src,tag,true);
    return PMPI_Irecv(buf,count,type,src,tag,comm,req);
}

extern "C" int MPI_Isend(const void* buf, int count, MPI_Datatype type, int dest,
                         int tag, MPI_Comm comm, MPI_Request* req)
{
    probe.post(req,dest,tag,false);
    return PMPI_Isend(buf,count,type,dest,tag,comm,req);
}

extern "C" int MPI_Test(MPI_Request* req, int* flag, MPI_Status* status)
{
    const int result=PMPI_Test(req,flag,status);
    if (probe.enabled) {
        auto* slot=std::find(probe.eligible,probe.eligible+4,req);
        if (probe.posted!=4 || probe.waiting_send ||
            current.mode==MixedExchange::some || slot==probe.eligible+4)
            probe.valid=false;
        else if (*flag || fixed_split(current.mode)) *slot=nullptr;
        ++probe.calls;
        ++probe.step_calls;
        if (*flag) ++probe.done;
    }
    return result;
}

extern "C" int MPI_Waitall(int n, MPI_Request req[], MPI_Status status[])
{
    probe.wait(n,req);
    return PMPI_Waitall(n,req,status);
}

extern "C" int MPI_Testsome(int n, MPI_Request req[], int* count, int indices[],
                            MPI_Status status[])
{
    const int result=PMPI_Testsome(n,req,count,indices,status);
    if (probe.enabled) {
        // A batch keeps a fixed extent, even as completed handles go null.
        if (probe.posted!=4 || current.mode!=MixedExchange::some || n!=probe.real)
            probe.valid=false;
        ++probe.calls;
        if (*count>0) probe.done+=*count;
    }
    return result;
}

namespace {
#endif
constexpr double inf=std::numeric_limits<double>::infinity();

struct Backend {
#ifdef HEAT2D_TEST_SLAB
    distributed::MixedSlab slab;
    explicit Backend(const Field& f) : slab(f.cols(),f.rows())
    {
        slab.scatter(rank==0 ? &f : nullptr);
    }
#ifdef HEAT2D_TEST_HYBRID
    void advance(int count, double dt, Mixed bc, distributed::MixedProfile* profile=nullptr,
                 int poll_rows=current.poll_rows)
    {
        if (profile) {
            probe=Probe{};
            probe.enabled=true;
        }
        CHECK(distributed::advance_mixed_hybrid(slab,count,alpha,k,dt,dx,dy,bc,
                                                threads,profile,current.mode,poll_rows,
                                                current.compact_walls)==threads);
        if (profile) {
            probe.enabled=false;
            CHECK(probe.valid && !probe.waiting_send && probe.posted==0);
            const bool posted=workers>1 && current.mode!=MixedExchange::blocking;
            CHECK(probe.finished==(posted ? count : 0));
            CHECK(!profile->workers.empty());
            CHECK(profile->workers[0].test_calls==probe.calls);
            CHECK(profile->workers[0].test_done==probe.done);
        }
    }
#else
    void advance(int count, double dt, Mixed bc)
    {
        slab.advance(count,alpha,k,dt,dx,dy,bc);
    }
#endif
    void read(Field& out)
    {
        // Make a missed boundary row or omitted layer visible on every gather.
        if (rank==0) {
            std::fill_n(out.exchange_data(),out.rows()*out.cols(),inf);
            std::fill_n(out.next(),out.rows()*out.cols(),inf);
        }
        slab.gather(rank==0 ? &out : nullptr);
    }
#else
    Field field;
    explicit Backend(const Field& f) : field(f) {}
    void advance(int count, double dt, Mixed bc)
    {
        CHECK(advance_mixed_omp(field,count,alpha,k,dt,dx,dy,bc)==workers);
    }
    void read(Field& out) const { out=field; }
#endif
};

struct Report {
    int pairs=0, heat_steps=0;
#ifdef HEAT2D_TEST_HYBRID
    int active_blocks=0;
    long double block_error=0;
#endif
    double difference=0;
    long double worst=0, cumulative=0;
    void compare(Field& actual, Field& expected)
    {
        for (int level=0; level<2; ++level) {
            const double error=max_difference(actual,expected);
            CHECK(error<=1e-12);
            difference=std::max(difference,error);
            actual.swap_buffers();
            expected.swap_buffers();
        }
        ++pairs;
    }
};

Field initial(int cols, int rows)
{
    Field f(cols,rows);
    for (int p=0; p<rows*cols; ++p) {
        f.exchange_data()[p]=10+(p*17)%31;
        f.next()[p]=-100-p;
    }
    // Distinct side-wall hot spots straddle the first row partition.
    const int cut=workers>1 ? (rows+workers-1)/workers : rows/2;
    f.exchange_data()[(cut-1)*cols]=90;
    f.exchange_data()[cut*cols+cols-1]=80;
    return f;
}

void all_walls(Report& report, int rows)
{
    const Field seed=initial(8,rows);
    const Boundary l[]={Dirichlet{0},NormalGradient{-2},Convection{8,40}};
    const Boundary r[]={Dirichlet{0},NormalGradient{4},Convection{2,-5}};
    const Boundary b[]={Dirichlet{0},NormalGradient{1},Convection{1,30}};
    const Boundary t[]={Dirichlet{0},NormalGradient{-3},Convection{10,50}};
    for (auto left : l) for (auto right : r) for (auto bottom : b) for (auto top : t) {
        const Mixed bc{left,right,bottom,top};
        const double dt=mixed_dt_limit(alpha,k,dx,dy,bc);
        for (int count : {0,1,2,17}) {
            Backend solver(seed);
            solver.advance(count,dt,bc);
            Field actual(seed.cols(),rows);
            solver.read(actual);
            if (rank==0) {
                Field expected=seed;
                advance_mixed(expected,count,alpha,k,dt,dx,dy,bc);
                report.compare(actual,expected);
            }
        }
    }
}

void balance(Report& report, Mixed bc)
{
    const double dt=mixed_dt_limit(alpha,k,dx,dy,bc);
    const int rows=workers>ny+1 ? workers+1 : ny+1;
    Field expected(nx+1,rows), actual(nx+1,rows);
    for (int j=0; j<rows; ++j)
        for (int i=0; i<=nx; ++i)
            expected.exchange_data()[j*(nx+1)+i]=20+0.5*i+0.25*j*j;
    Backend solver(expected);
    solver.advance(0,dt,bc);
    solver.read(actual);
    long double start=0, exchanged=0, corners=0;
    if (rank==0) {
        advance_mixed(expected,0,alpha,k,dt,dx,dy,bc);
        report.compare(actual,expected);
        start=energy(actual);
    }
    for (int s=0; s<steps; ++s) {
        solver.advance(1,dt,bc);
        solver.read(actual);
        if (rank!=0) continue;
        advance_mixed(expected,1,alpha,k,dt,dx,dy,bc);
        report.compare(actual,expected);
        // Compute storage and power from the two parallel layers only.
        const auto after=energy(actual);
        actual.swap_buffers();
        const auto before=energy(actual);
        const auto q=power(actual,bc);
        actual.swap_buffers();
        exchanged+=dt*q.total();
        corners+=dt*q.corner;
        const auto residual=std::abs(after-before+dt*q.total());
        const auto drift=std::abs(after-start+exchanged);
        CHECK(residual<1e-12L && drift<1e-11L);
        report.worst=std::max(report.worst,residual);
        report.cumulative=std::max(report.cumulative,drift);
        ++report.heat_steps;
    }
    if (rank==0) CHECK(std::abs(corners)>1e-3L);
}

void reject_unchanged()
{
    const int rows=std::max(5,workers);
    Field seed=initial(7,rows), out(7,rows);
    const Mixed bc=transient[0].bc;
    const double dt=mixed_dt_limit(alpha,k,dx,dy,bc);
    Backend solver(seed);
    const auto unchanged=[&] {
        solver.read(out);
        if (rank==0) {
            CHECK(max_difference(out,seed)==0);
            CHECK(std::equal(out.next(),out.next()+7*rows,seed.next()));
        }
    };
    const auto reject=[&](int count, double step, Mixed walls) {
        must_throw<std::invalid_argument>([&] { solver.advance(count,step,walls); });
        unchanged();
    };
    reject(-1,dt,bc);
    reject(1,std::nextafter(dt,inf),bc);
    Mixed conflict=bc;
    conflict.bottom=Dirichlet{41};
    reject(0,dt,conflict);
#ifdef HEAT2D_TEST_SLAB
    if (workers>1) {
        reject(rank==0 ? 0 : 1,dt,bc);
        Mixed changed=bc;
        if (rank!=0) changed.right=Convection{2,1};
        reject(1,dt,changed);
    }
#endif
#ifdef HEAT2D_TEST_HYBRID
    const auto reject_team=[&](int request, MixedExchange mode, int interval,
                               bool compact=false) {
        must_throw<std::invalid_argument>([&] {
            distributed::advance_mixed_hybrid(solver.slab,1,alpha,k,dt,dx,dy,bc,
                                              request,nullptr,mode,interval,compact);
        });
        unchanged();
    };
    reject_team(0,current.mode,current.poll_rows);
    reject_team(threads,current.mode,uses_polling(current.mode) ? 0 : 1);
    reject_team(threads,current.mode,-1);
    if (current.mode!=MixedExchange::direct)
        reject_team(threads,current.mode,current.poll_rows,true);
    if (workers>1 && current.compact_walls)
        reject_team(threads,MixedExchange::direct,current.poll_rows,rank==0);
    if (workers>1) {
        reject_team(rank==0 ? threads+1 : threads,current.mode,current.poll_rows);
        // All ranks must fail before projecting Dirichlet values or posting a request.
        const auto mode=rank==0 ? current.mismatch : current.mode;
        reject_team(threads,mode,uses_polling(mode) ? 1 : 0);
        if (uses_polling(current.mode))
            reject_team(threads,current.mode,rank==0 ? 4 : 16);
    }
#endif
}

#ifdef HEAT2D_TEST_SLAB
void invalid_slab()
{
    using distributed::MixedSlab;
    const int rows=std::max(5,workers);
    if (workers>1)
        must_throw<std::invalid_argument>([&] { MixedSlab different(7+rank,rows); });
    if (workers>3)
        must_throw<std::invalid_argument>([] { MixedSlab empty(7,3); });

    MixedSlab slab(7,rows);
    Field seed=initial(7,rows), wrong(6,rows);
    Field* root=rank==0 ? &seed : nullptr;
    Field* bad=rank==0 ? &wrong : nullptr;
    must_throw<std::logic_error>([&] { slab.advance(1,alpha,k,1./128,dx,dy,{}); });
    must_throw<std::logic_error>([&] { slab.gather(root); });
    must_throw<std::invalid_argument>([&] { slab.scatter(nullptr); });
    must_throw<std::invalid_argument>([&] { slab.scatter(bad); });
    slab.scatter(root);
    must_throw<std::invalid_argument>([&] { slab.gather(bad); });
}
#endif

#ifdef HEAT2D_TEST_HYBRID
struct Block { int first, rows; };

// Independent two-level decomposition. Global extra rows go to early
// ranks and local extra rows to early threads within each rank.
Block block(int rows, int p, int t)
{
    const int owned=rows/workers+(p<rows%workers);
    const int start=p*(rows/workers)+std::min(p,rows%workers);
    return {start+t*(owned/threads)+std::min(t,owned%threads),
            owned/threads+(t<owned%threads)};
}

// Local budgets expose equal and opposite interface errors hidden by
// a global sum. Outside the two side walls, physical ends are insulated.
void block_budget(Report& report, Field& f, Block part, double dt,
                  NormalGradient left, Convection right)
{
    if (part.rows==0) return;
    const int cols=f.cols(), rows=f.rows(), end=part.first+part.rows;
    const double* old=f.next();
    long double change=0, outward=0;
    for (int j=part.first; j<end; ++j) {
        const double height=width(j,rows-1,dy);
        outward+=height*(-k*left.g+right.h*(old[j*cols+cols-1]-right.ambient));
        for (int i=0; i<cols; ++i) {
            const int pos=j*cols+i;
            const double area=width(i,cols-1,dx);
            change+=(k/alpha)*height*area*(f.current()[pos]-old[pos]);
            // A single-row worker may have two distinct cut faces.
            if (j==part.first && j>0) outward+=k*area*(old[pos]-old[pos-cols])/dy;
            if (j==end-1 && end<rows) outward+=k*area*(old[pos]-old[pos+cols])/dy;
        }
    }
    const auto error=std::abs(change+dt*outward);
    CHECK(error<1e-12L);
    report.block_error=std::max(report.block_error,error);
    ++report.active_blocks;
}

// Derive the polling budget from global neighbors, independently of
// the solver's split ranges. A test may complete none or all of the requests.
void check_polling(const distributed::MixedWorker& w, int rows, int t, int count, int interval)
{
    CHECK(std::isfinite(w.test_s) && w.test_s>=0);
    CHECK(std::abs(w.exchange_s-(w.post_s+w.test_s+w.wait_s))<1e-12);
    const auto part=block(rows,rank,t);
    const int lo=block(rows,rank,0).first;
    const int hi=rank+1<workers ? block(rows,rank+1,0).first : rows;
    int independent=0;
    for (int j=part.first; j<part.first+part.rows; ++j) {
        if ((j==lo && j>0) || (j+1==hi && hi<rows)) continue;
        ++independent;
    }
    CHECK(w.rows==part.rows);
    if (w.rows) CHECK(w.first==part.first);
    for (double time : {w.recv_wait_s,w.send_wait_s})
        CHECK(std::isfinite(time) && time>=0);
    if (separates_waits(current.mode) && workers>1) {
        int edges=part.rows-independent;
        if (primary_edges(current.mode)) {
            // Count one dependent endpoint for a single-row slab, even
            // if that row reads both halos.
            edges=t==0 ? std::min(hi-lo,(lo>0)+(hi<rows)) : 0;
            CHECK(w.halo_wait_s==0);
        }
        if (current.mode==MixedExchange::shift && threads>1) {
            const int moved=std::min(4,block(rows,rank,0).rows/8);
            if (t==0) independent-=moved;
            if (t==1) independent+=moved;
        }
        if (current.mode==MixedExchange::direct_balance && threads==2 &&
            distributed::mixed_wide_available()) {
            const int moved=std::min(8,((hi-lo+1)/2)/4);
            independent+=t==0 ? -moved : moved;
        }
        if (fixed_split(current.mode) && threads==2) {
            const bool inner=rank>0 && rank+1<workers;
            const int quota=std::string_view(current.name).substr(0,14)=="direct-i8-o8-4" ?
                (rank==workers-1 ? 4 : 8) : current.name[inner ? 8 : 11]-'0';
            const int moved=std::min(quota,block(rows,rank,0).rows/4);
            independent+=t==0 ? -moved : moved;
        }
        CHECK(w.independent_rows==independent && w.edge_rows==edges);
        CHECK(std::abs(w.wait_s-(w.recv_wait_s+w.send_wait_s))<1e-12);
        if (t==0 && count>=6) CHECK(w.recv_wait_s>0 && w.send_wait_s>0);
        if (t!=0) CHECK(w.recv_wait_s==0 && w.send_wait_s==0);
    } else {
        CHECK(w.recv_wait_s==0 && w.send_wait_s==0);
    }
    if (t!=0 || workers==1 || interval==0 || independent<=interval) {
        CHECK(w.test_calls==0 && w.test_sweeps==0 && w.test_done==0 && w.test_s==0);
        return;
    }
    const std::uint64_t n=count, neighbors=(lo>0)+(hi<rows);
    const auto requests=neighbors*(polls_receives(current.mode) ? 1 : 2);
    const std::uint64_t checkpoints=current.mode==MixedExchange::limited || fixed_split(current.mode) ? 1 :
                                    (independent-1)/interval;
    CHECK(w.test_sweeps>=n && w.test_sweeps<=n*checkpoints);
    if (current.mode==MixedExchange::some) {
        CHECK(w.test_calls==w.test_sweeps);
    } else {
        // The first sweep visits every eligible slot. Any later sweep
        // visits at least one and at most all original slots.
        CHECK(w.test_calls>=n*requests+(w.test_sweeps-n));
        CHECK(w.test_calls<=w.test_sweeps*requests);
    }
    CHECK(w.test_done<=n*requests);
}

// Every worker participates in the step barrier, even if it owns no rows.
// Only thread zero can post or wait for MPI requests. test_ns is a duration.
void check_timeline(const distributed::MixedProfile& profile, int count)
{
    if (!profile.trace_steps || workers==1 || !direct_protocol(current.mode)) {
        CHECK(profile.timeline.empty());
        return;
    }
    CHECK(profile.timeline.size()==static_cast<std::size_t>(threads)*count);
    for (int step=0; step<count; ++step) {
        std::uint64_t last_arrival=0;
        std::uint64_t first_leave=std::numeric_limits<std::uint64_t>::max();
        for (int t=0; t<threads; ++t) {
            const auto i=static_cast<std::size_t>(t)*count+step;
            const auto& p=profile.timeline[i];
            CHECK(p.begin_ns>0 && p.begin_ns<=p.arrive_ns && p.arrive_ns<=p.leave_ns);
            if (step) CHECK(profile.timeline[i-1].leave_ns<=p.begin_ns);
            last_arrival=std::max(last_arrival,p.arrive_ns);
            first_leave=std::min(first_leave,p.leave_ns);
            if (t==0) {
                CHECK(p.begin_ns<=p.posted_ns && p.posted_ns<=p.ready_ns);
                CHECK(p.ready_ns<=p.received_ns && p.received_ns<=p.edges_ns);
                CHECK(p.edges_ns<=p.sent_ns && p.sent_ns<=p.arrive_ns);
                CHECK(p.test_ns<=p.ready_ns-p.posted_ns);
                if (!profile.workers[0].test_calls) CHECK(p.test_ns==0);
            } else {
                CHECK(!p.posted_ns && !p.ready_ns && !p.received_ns);
                CHECK(!p.edges_ns && !p.sent_ns && !p.test_ns);
            }
        }
        CHECK(last_arrival<=first_leave);
    }
}

void profiled(Report& report, int rows)
{
    const NormalGradient left{-2};
    const Convection right{8,60};
    const Mixed bc{left,right,NormalGradient{0},NormalGradient{0}};
    const double dt=mixed_dt_limit(alpha,k,dx,dy,bc);
    Field expected=initial(13,rows), actual(13,rows);
    Backend solver(expected);
    distributed::MixedProfile profile;
    profile.trace_steps=true;
    profile.timeline.resize(1); // unrelated modes must discard stale records
    for (int count : {1,6,17}) {
        solver.advance(count,dt,bc,&profile);
        check_timeline(profile,count);
        CHECK(profile.workers.size()==static_cast<std::size_t>(threads));
        for (int t=0; t<threads; ++t) {
            const auto& w=profile.workers[t];
            for (double time : {w.exchange_s,w.post_s,w.wait_s,w.compute_s,
                                w.halo_wait_s,w.step_wait_s})
                CHECK(std::isfinite(time) && time>=0);
            check_polling(w,rows,t,count,current.poll_rows);
            if (t!=0 || workers==1) CHECK(w.exchange_s==0 && w.post_s==0 && w.wait_s==0);
            if (current.mode==MixedExchange::blocking) CHECK(w.post_s==0);
            // A thick multi-rank slab should record actual nonblocking submissions.
            if (t==0 && workers>1 && rows>=3*workers && count==17 &&
                current.mode!=MixedExchange::blocking) CHECK(w.post_s>0);
            if (threads==1 || workers==1) CHECK(w.halo_wait_s==0);
            if (threads==1) CHECK(w.step_wait_s==0);
        }
        solver.read(actual);
        if (rank!=0) continue;
        advance_mixed(expected,count,alpha,k,dt,dx,dy,bc);
        report.compare(actual,expected);
        for (int p=0; p<workers; ++p)
            for (int t=0; t<threads; ++t)
                block_budget(report,actual,block(rows,p,t),dt,left,right);
    }
}
// PMPI audit of the actual unprofiled update. No wrappers in the timing
// executable. Use the same geometry, boundaries, seed and optional affinity.
void audit_splits(int argc, char** argv)
{
    CHECK(workers==4 && threads==2);
    const bool ends=std::string_view(argv[1])=="--arrival-audit";
    const bool paired=std::string_view(argv[1])=="--handoff-audit";
    const bool onset=std::string_view(argv[1])=="--onset-audit";
    const bool pin=argc!=2;
#ifdef __linux__
    bench::Team team{rank,workers,threads,{}};
    if (pin) {
        CHECK(argc==10);
        bench::parse_cpus(team,argv+2);
        bench::placement(team,true);
    }
#else
    (void)argv;
    CHECK(!pin);
#endif
    const auto seed=bench::initial(256);
    const auto walls=bench::walls("DRNR");
    constexpr double h=1./256, dt=h*h/8;
    Field expected=seed, out(257,257);
    if (!rank) advance_mixed(expected,96,1,1,dt,h,h,walls);
    if (!rank) std::cout << "mode,rank,steps,calls,done,extra_sweeps,current,previous\n";
    for (auto trial : exchanges) {
        const bool reordered=trial.mode==MixedExchange::direct_i8_o8_pair_in ||
                             trial.mode==MixedExchange::direct_i8_o8_pair_out ||
                             trial.mode==MixedExchange::direct_i8_o8_pair_down;
        if (onset) {
            if (!reordered && trial.mode!=MixedExchange::direct_i8_o8_pair) continue;
        } else if (reordered) {
            continue;
        } else if (paired) {
            if (!pair_split(trial.mode) && trial.mode!=MixedExchange::direct_i8_o8 &&
                trial.mode!=MixedExchange::direct_i8_o8_4) continue;
        } else if (pair_split(trial.mode)) {
            continue;
        } else if (ends) {
            if (trial.mode!=MixedExchange::direct_i8_o0 && trial.mode!=MixedExchange::direct_i8_o4 &&
                trial.mode!=MixedExchange::direct_i8_o8 && trial.mode!=MixedExchange::direct_i8_o8_4) continue;
        } else if (trial.mode==MixedExchange::direct_i8_o8_4 ||
                   (!fixed_split(trial.mode) && trial.mode!=MixedExchange::direct_tuned &&
                    trial.mode!=MixedExchange::direct_balance)) continue;
        current=trial;
        Backend solver(seed);
        probe=Probe{};
        probe.enabled=probe.audit=true;
        CHECK(distributed::advance_mixed_hybrid(solver.slab,96,1,1,dt,h,h,walls,
                                                2,nullptr,current.mode,16)==2);
        probe.enabled=false;
        CHECK(probe.valid && !probe.waiting_send && !probe.posted && probe.finished==96);
        CHECK(probe.calls==96u*(1+(rank==1 || rank==2))+probe.extra);
        CHECK(probe.done<=probe.calls);
        solver.read(out);
#ifdef __linux__
        if (pin) bench::placement(team,false);
#endif
        const int counts[]={int(probe.calls),int(probe.done),probe.extra};
        int all[12]{};
        MPI_Gather(counts,3,MPI_INT,all,3,MPI_INT,0,MPI_COMM_WORLD);
        if (rank) continue;
        const double now=max_difference(expected,out);
        expected.swap_buffers();
        out.swap_buffers();
        const double prev=max_difference(expected,out);
        expected.swap_buffers();
        CHECK(now<=1e-12 && prev<=1e-12);
        for (int p=0; p<4; ++p)
            std::cout << trial.name << ',' << p << ",96," << all[3*p] << ',' << all[3*p+1]
                      << ',' << all[3*p+2] << ',' << now << ',' << prev << '\n';
    }
}

// With the test plate's alpha, k and dy, 2*ry*Bi is 1/2. Forming
// Bi*(ambient-wall) first would overflow despite this stable timestep.
void strong_horizontal_cooling()
{
    const int rows=std::max(3,workers);
    constexpr int cols=17;
    const Mixed bc{NormalGradient{0},NormalGradient{0},
                   Convection{5e306,0},Convection{5e306,0}};
    Field seed(cols,rows), actual(cols,rows);
    std::fill_n(seed.exchange_data(),cols*rows,1024.0);
    Backend solver(seed);
    solver.advance(1,2.5e-308,bc);
    solver.read(actual);
    if (rank) return;
    for (int j=0; j<rows; ++j) {
        const double expected=j==0 || j==rows-1 ? 512.0 : 1024.0;
        for (int i=0; i<cols; ++i) {
            CHECK(std::abs(actual.at(i,j)-expected)<1e-12);
            CHECK(actual.next()[j*cols+i]==1024.0);
        }
    }
    std::cout << "strong_horizontal_cooling=passed mode=" << current.name << '\n';
}

// Ensure long subdomains actually reach each polling stride. Include
// INT_MAX to exercise the no-checkpoint path without signed overflow.
void poll_ranges()
{
    constexpr int cols=65;
    const int rows=66*workers*threads+1;
    const auto seed=initial(cols,rows);
    const auto bc=transient[0].bc;
    const double dt=mixed_dt_limit(alpha,k,dx,dy,bc);
    Report report;
    Field actual(cols,rows);
    for (int count : {3,6}) {
        auto expected=seed;
        if (rank==0) advance_mixed(expected,count,alpha,k,dt,dx,dy,bc);
        for (int interval : {4,16,64,std::numeric_limits<int>::max()}) {
            for (bool measure : {false,true}) {
                Backend solver(seed);
                distributed::MixedProfile profile;
                profile.trace_steps=count==6;
                profile.timeline.resize(1);
                solver.advance(count,dt,bc,measure ? &profile : nullptr,interval);
                if (measure) {
                    check_timeline(profile,count);
                    CHECK(profile.workers.size()==static_cast<std::size_t>(threads));
                    for (int t=0; t<threads; ++t)
                        check_polling(profile.workers[t],rows,t,count,interval);
                }
                solver.read(actual);
                if (rank==0) report.compare(actual,expected);
            }
        }
    }
    if (rank==0) {
        CHECK(report.pairs==16);
        std::cout << "poll_range_pairs=" << report.pairs << " rows=" << rows
                  << " cols=" << cols << " mode=" << current.name << " max_range_diff=" << report.difference << '\n';
    }
}
#endif

void test()
{
#ifdef HEAT2D_TEST_SLAB
    invalid_slab();
#endif
    Report report;
    reject_unchanged();
    all_walls(report,std::max(5,2*workers+1));  // remainder and interior halos
    all_walls(report,std::max(3,workers));  // one row per rank for P>=3
    int heights=2;
#ifdef HEAT2D_TEST_HYBRID
    all_walls(report,std::max(4,2*workers));  // two distinct edge rows for P>=2
    all_walls(report,4*workers+3);           // internal work even between two MPI cuts
    heights+=2;
#endif
    for (const auto& example : transient) balance(report,example.bc);
    int expected_pairs=heights*81*4+3*(steps+1);
#ifdef HEAT2D_TEST_HYBRID
    profiled(report,std::max(3,workers));
    profiled(report,std::max(4,2*workers));
    profiled(report,2*workers*threads+1);
    expected_pairs+=9;
#endif
    if (rank==0) {
        CHECK(report.pairs==expected_pairs);
        std::cout << std::setprecision(17) << "workers=" << workers
#ifdef HEAT2D_TEST_HYBRID
                  << " threads=" << threads << " mode=" << current.name
                  << " profile_pairs=9"
                  << " active_blocks=" << report.active_blocks
                  << " max_block_error=" << report.block_error
#endif
                  << " wall_sets=81 field_pairs=" << report.pairs
                  << " heat_steps=" << report.heat_steps
                  << " max_abs_diff=" << report.difference
                  << " max_step_error=" << report.worst
                  << " max_cumulative_error=" << report.cumulative << '\n';
    }
}
} // namespace

#ifdef HEAT2D_TEST_SLAB
int main(int argc, char** argv)
{
#ifdef HEAT2D_TEST_HYBRID
    int provided=0;
    MPI_Init_thread(&argc,&argv,MPI_THREAD_FUNNELED,&provided);
    threads=omp_get_max_threads();
#else
    MPI_Init(&argc,&argv);
#endif
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&workers);
    try {
#ifdef HEAT2D_TEST_HYBRID
        CHECK(provided>=MPI_THREAD_FUNNELED);
        if (argc>=2 && (std::string_view(argv[1])=="--split-audit" ||
                        std::string_view(argv[1])=="--arrival-audit" ||
                        std::string_view(argv[1])=="--handoff-audit" ||
                        std::string_view(argv[1])=="--onset-audit")) {
            audit_splits(argc,argv);
            MPI_Finalize();
            return 0;
        }
        using heat2d::distributed::parse_mixed_exchange;
        must_throw<std::invalid_argument>([] { parse_mixed_exchange("unsupported"); });
        for (auto bad : {"direct-i4-o2","direct-i9-o0","direct-i0-o4x","direct-i0-o","direct-i8-o8-0","direct-i4-o4-pair","direct-i8-o8-pairx",
                         "direct-i8-o8-pair-up","direct-i8-o8-4-pair-in","direct-i8-o8-pair-outx"})
            must_throw<std::invalid_argument>([&] { parse_mixed_exchange(bad); });
        // Retain the exhaustive standalone run. CTest distributes the
        // same list over four disjoint groups per team shape.
        constexpr int groups=4;
        int group=-1;
        if (argc!=1) {
            CHECK(argc==3 && std::string_view(argv[1])=="--group");
            const std::string_view id=argv[2];
            CHECK(id.size()==1 && id[0]>='0' && id[0]<'0'+groups);
            group=id[0]-'0';
        }
        int tested=0;
        for (const auto& trial : exchanges) {
            const auto index=&trial-exchanges;
            if (group>=0 && index%groups!=group) continue;
            ++tested;
            // direct-compact changes the wall computation, not the MPI protocol.
            CHECK(parse_mixed_exchange(trial.compact_walls ? "direct" : trial.name)==trial.mode);
            const std::string_view name=trial.name;
            const bool fixed=name.substr(0,8)=="direct-i";
            CHECK(fixed_split(trial.mode)==fixed);
            if (fixed) {
                CHECK(split_rows(trial.mode,true)==name[8]-'0');
                CHECK(split_rows(trial.mode,false)==name[11]-'0');
                const auto suffix=name.find("-pair");
                CHECK(pair_split(trial.mode)==(suffix!=name.npos));
                CHECK(split_rows(trial.mode,false,true)==name.substr(0,suffix).back()-'0');
            }
            const bool primary=fixed || trial.mode==MixedExchange::direct || trial.mode==MixedExchange::direct_pair ||
                               trial.mode==MixedExchange::direct_wide || trial.mode==MixedExchange::direct_tuned ||
                               trial.mode==MixedExchange::direct_cut || trial.mode==MixedExchange::direct_face ||
                               trial.mode==MixedExchange::direct_balance || trial.mode==MixedExchange::shift;
            const bool separate=primary || trial.mode==MixedExchange::staged;
            CHECK(wide_cuts(trial.mode)==(fixed || name=="direct-cut" || name=="direct-tuned" || name=="direct-balance"));
            CHECK(compact_faces(trial.mode)==(fixed || name=="direct-face" || name=="direct-tuned" || name=="direct-balance"));
            CHECK(primary_edges(trial.mode)==primary);
            CHECK(separates_waits(trial.mode)==separate);
            CHECK(polls_receives(trial.mode)==(separate || trial.mode==MixedExchange::recv));
            CHECK(uses_polling(trial.mode)==(trial.poll_rows>0));
            current=trial;
            test();
            if (uses_polling(current.mode)) poll_ranges();
            if (direct_protocol(current.mode)) strong_horizontal_cooling();
        }
        const int total=static_cast<int>(std::size(exchanges));
        CHECK(tested==(group<0 ? total : (total+groups-1-group)/groups));
        if (rank==0) std::cout << "exchange_group=" << group << " cases=" << tested << '\n';
#else
        test();
#endif
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
#else
int main()
{
    workers=omp_get_max_threads();
    test();
}
#endif
