#pragma once
#include "heat2d/mixed_hybrid.hpp"
#ifdef HEAT2D_ONSET_PROBE
#include "mixed_window.hpp"
#endif

namespace heat2d::bench {
// This storage exists only in the diagnostic executable. One writer per
// lane. The phase is set outside the parallel region and never changes
// within a solve. A negative phase disables all clock reads in the loop.
inline int cut_phase=-1;
#ifdef HEAT2D_ARRIVAL_PROBE
struct PollSample {
    std::uint64_t sweep_ns=0;
    unsigned mask=0; // bit 0: down (rank+1), bit 1: up (rank-1)
};
inline PollSample poll_samples[96]{};
#endif
alignas(64) inline distributed::MixedStepTrace cut_rows[2*96]{};
inline bool cut_enabled(int step,int phase)
{
#ifdef HEAT2D_ONSET_PROBE
    return phase>=0 && step>=window_start(phase) && step<window_start(phase)+16;
#elif defined(HEAT2D_HANDOFF_PROBE)
    // Include both members of a real transition. Never wrap 96 back to 1.
    return phase>=0 && ((step<95 && step%8==phase) || (step>0 && (step-1)%8==phase));
#else
    return step%8==phase;
#endif
}
#ifdef HEAT2D_ONSET_PROBE
inline void begin_window(int id,int step)
{
    if (step==window_start(cut_phase)) usage[id].begin();
}
inline void end_window(int id,int step)
{
    if (step==window_start(cut_phase)+15) usage[id].finish();
}
inline void mark_post(int step,int which,std::uint64_t time)
{
    posting[step][which]=time;
}
#endif
inline distributed::MixedStepTrace* cut_sample(int id,int step)
{
    return cut_enabled(step,cut_phase) ? cut_rows+96*id : nullptr;
}
} // namespace heat2d::bench
