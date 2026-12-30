#pragma once
#include "heat2d/mixed_mpi.hpp"
#include <cstdint>
#include <string_view>
#include <vector>

namespace heat2d::distributed {
// split is a control: same independent/edge row order as overlap,
// but it waits for the same four requests before doing any computation.
enum class MixedExchange {
    blocking, split, overlap, poll, limited, recv, some, staged, direct, shift,
    direct_pair, direct_wide, direct_tuned, direct_cut, direct_face, direct_balance,
    // Contiguous, inner-major: used in the collective argument check.
    direct_i0_o0, direct_i0_o4, direct_i0_o8,
    direct_i4_o0, direct_i4_o4, direct_i4_o8,
    direct_i8_o0, direct_i8_o4, direct_i8_o8,
    direct_i8_o8_4, // first rank gives 8 rows, last rank 4, inner ranks 8
    direct_i8_o8_pair, direct_i8_o8_4_pair,
    direct_i8_o8_pair_in, direct_i8_o8_pair_out, direct_i8_o8_pair_down
};
constexpr bool ordered_pair(MixedExchange mode)
{
    return mode==MixedExchange::direct_i8_o8_pair_in ||
           mode==MixedExchange::direct_i8_o8_pair_out ||
           mode==MixedExchange::direct_i8_o8_pair_down;
}
constexpr bool pair_split(MixedExchange mode)
{
    return ordered_pair(mode) || mode==MixedExchange::direct_i8_o8_pair || mode==MixedExchange::direct_i8_o8_4_pair;
}
constexpr bool fixed_split(MixedExchange mode)
{
    return pair_split(mode) || (mode>=MixedExchange::direct_i0_o0 && mode<=MixedExchange::direct_i8_o8_4);
}
// Requested independent rows. The stepper limits the transfer on thin slabs.
constexpr int split_rows(MixedExchange mode, bool inner, bool last=false)
{
    if (ordered_pair(mode) || mode==MixedExchange::direct_i8_o8_pair) return 8;
    if (mode==MixedExchange::direct_i8_o8_4 || mode==MixedExchange::direct_i8_o8_4_pair)
        return last ? 4 : 8;
    if (!fixed_split(mode)) return 0;
    const int index=static_cast<int>(mode)-static_cast<int>(MixedExchange::direct_i0_o0);
    return 4*(inner ? index/3 : index%3);
}
// True when this build and CPU can execute the 256-bit interior loop.
bool mixed_wide_available();
// The four cells share the independent-row vector loop. A changes
// received-halo interiors, B changes only the horizontal physical faces.
constexpr bool wide_cuts(MixedExchange mode)
{
    return mode==MixedExchange::direct_cut || mode==MixedExchange::direct_tuned ||
           mode==MixedExchange::direct_balance || fixed_split(mode);
}
constexpr bool compact_faces(MixedExchange mode)
{
    return mode==MixedExchange::direct_face || mode==MixedExchange::direct_tuned ||
           mode==MixedExchange::direct_balance || fixed_split(mode);
}
constexpr bool wide_family(MixedExchange mode)
{
    return mode==MixedExchange::direct_wide || wide_cuts(mode) || compact_faces(mode);
}
constexpr bool direct_protocol(MixedExchange mode)
{
    return mode==MixedExchange::direct || mode==MixedExchange::direct_pair ||
           wide_family(mode);
}
constexpr bool primary_edges(MixedExchange mode)
{
    return direct_protocol(mode) || mode==MixedExchange::shift;
}
constexpr bool separates_waits(MixedExchange mode)
{
    return mode==MixedExchange::staged || primary_edges(mode);
}
constexpr bool polls_receives(MixedExchange mode)
{
    return mode==MixedExchange::recv || separates_waits(mode);
}
constexpr bool uses_polling(MixedExchange mode)
{
    return mode==MixedExchange::poll || mode==MixedExchange::limited ||
           polls_receives(mode) || mode==MixedExchange::some;
}
MixedExchange parse_mixed_exchange(std::string_view name);

// Per rank, one entry per OpenMP worker, in thread ID order.
// Durations sum across steps for ONE worker and overlap across workers.
struct MixedWorker {
    int first=0, rows=0; // nominal global block; edge execution may move to thread zero
    double exchange_s=0, compute_s=0, halo_wait_s=0, step_wait_s=0;
    // exchange_s = post_s + test_s + wait_s. In blocking mode, wait_s includes
    // both complete Sendrecv calls and post_s stays zero.
    double post_s=0, wait_s=0, test_s=0;
    // Calls count MPI invocations (one per sweep for Testsome); done counts
    // completed real requests (only receives for recv), never MPI_PROC_NULL.
    std::uint64_t test_calls=0, test_done=0, test_sweeps=0;
    // Only staged/direct/shift time the receive and send waits separately.
    double recv_wait_s=0, send_wait_s=0;
    int independent_rows=0, edge_rows=0; // per-step execution counts
    double loop_s=0, cpu_s=0;
    long involuntary=0, voluntary=0;
};

// Optional direct trace, thread-major. Only the primary posts or waits.
// Times are monotonic clock readings, except test_ns (poll duration).
// Across ranks compare only within a verified common Linux time namespace.
struct MixedStepTrace {
    std::uint64_t begin_ns=0, posted_ns=0, ready_ns=0, received_ns=0;
    std::uint64_t edges_ns=0, sent_ns=0, arrive_ns=0, leave_ns=0, test_ns=0;
};

struct MixedProfile {
    std::vector<MixedWorker> workers;
    bool trace_threads=false; // optional Linux counters for the whole step loop
    bool trace_steps=false; // direct, multiple ranks only
    std::vector<MixedStepTrace> timeline; // [thread * steps + step]
};

// Collective on MPI_COMM_WORLD from the MPI initialization thread, outside
// a parallel region. Requires at least MPI_THREAD_FUNNELED. Same slab and
// dual-buffer semantics as MixedSlab::advance. Returns the actual team size.
// Polling requires a positive poll_rows. Between chunks the initial thread
// checks all active requests (poll), only at the first checkpoint (limited),
// only receives (recv/staged/direct/shift), or all at once (some).
// staged separates waits. direct and shift update all dependent rows on
// thread zero; shift also delegates up to four independent rows to thread one.
// direct_pair changes only the end-of-step synchronization for two threads
// on multiple ranks. It spins actively; use dedicated cores. Other team sizes
// use the ordinary direct path. No tasks or cancellation in the step loop.
// direct_wide uses a disjoint-buffer AVX2 loop for independent row interiors
// on capable GNU/x86-64 hosts. Otherwise it falls back to regular direct.
// direct_cut adds the wide loop to received-halo row interiors only.
// direct_face instead splits horizontal walls into corners and a uniform
// middle. direct_tuned enables both additions. All share the same fallback.
// direct_balance also gives thread one up to eight independent rows from
// thread zero on two-thread teams. Other team sizes keep the tuned split.
// direct-i{0,4,8}-o{0,4,8} uses the tuned kernels and at most one
// receive sweep after poll_rows rows. i = two neighbors, o = one neighbor.
// With two threads, move at most a quarter of the nominal primary block.
// The -pair suffix on direct-i8-o8 and direct-i8-o8-4 selects the same
// two-party step gate as direct_pair, with the same team-size restrictions.
// On 4 x 2, -pair-in/out send toward/away from the middle first on
// the two inner ranks. -pair-down sends to rank+1 first on both.
// Other team shapes use the ordinary -pair order. Receives never move.
// compact_walls only changes direct's horizontal physical wall calculation.
// It leaves the polling interval, row partition and MPI requests unchanged.
int advance_mixed_hybrid(MixedSlab& slab, int steps, double alpha, double k, double dt,
                         double dx, double dy, Mixed bc, int threads,
                         MixedProfile* profile=nullptr,
                         MixedExchange mode=MixedExchange::blocking, int poll_rows=0,
                         bool compact_walls=false);
} // namespace heat2d::distributed
