#pragma once
// Only the Linux diagnostic target is built with HEAT2D_CPU_PROBE.
// Nothing here, including the off-level branch, is in the timing binary.
#include "mixed_switch.hpp"
#include <array>
#include <memory>
#include <thread>

namespace heat2d::bench {
using Tick=std::uint64_t;

enum class Level { off, wall, cpu, all, sparse, control, thin, watch, pulse };
inline bool low_rate(Level v) { return v==Level::thin || v==Level::watch || v==Level::pulse; }
inline Tick clock_ns(clockid_t clock)
{
    timespec ts{};
    if (clock_gettime(clock,&ts)!=0) return 0;
    return Tick(ts.tv_sec)*1000000000+ts.tv_nsec;
}

// Read both events together. Retain enabled and running intervals rather
// than scaling or interpreting data collected while multiplexed.
class UserCounters {
    int cycles=-1, instructions=-1;
    static int open_event(int type, int leader)
    {
        perf_event_attr a{};
        a.size=sizeof(a);
        a.type=PERF_TYPE_HARDWARE;
        a.config=type;
        a.disabled=leader<0;
        a.exclude_kernel=a.exclude_hv=1;
        a.read_format=PERF_FORMAT_GROUP|PERF_FORMAT_TOTAL_TIME_ENABLED|PERF_FORMAT_TOTAL_TIME_RUNNING;
        return static_cast<int>(::syscall(SYS_perf_event_open,&a,0,-1,leader,PERF_FLAG_FD_CLOEXEC));
    }
    void release()
    {
        if (instructions>=0) ::close(instructions);
        if (cycles>=0) ::close(cycles);
    }

public:
    using Values=std::array<Tick,5>;
    UserCounters()
    {
        cycles=open_event(PERF_COUNT_HW_CPU_CYCLES,-1);
        if (cycles>=0) instructions=open_event(PERF_COUNT_HW_INSTRUCTIONS,cycles);
        if (instructions<0 || ::ioctl(cycles,PERF_EVENT_IOC_ENABLE,PERF_IOC_FLAG_GROUP)<0) {
            const int error=errno;
            release();
            throw std::system_error(error,std::generic_category(),"user cycles/instructions");
        }
    }
    UserCounters(const UserCounters&)=delete;
    UserCounters& operator=(const UserCounters&)=delete;
    ~UserCounters() { release(); }
    bool read(Values& v) const noexcept
    {
        ssize_t n;
        do {
            n=::read(cycles,v.data(),sizeof(v));
        } while (n<0 && errno==EINTR);
        return n==sizeof(v) && v[0]==2;
    }
};

struct Slice {
    int step, begin, end;
    Tick outer, start, stop, last, cpu, cycles, ins, enabled, running;
};

struct alignas(64) Recorder {
    Level level=Level::off;
    int offset=0, rank=0;
    std::thread::id owner;
    bool invalid=false;
    std::size_t count=0;
    std::array<Slice,288> data{};
    std::unique_ptr<SwitchSampler> switches;
    std::unique_ptr<UserCounters> pmu;
    std::vector<SwitchEvent> events;

    void prepare(Level kind, int phase, int process)
    {
        owner=std::this_thread::get_id();
        offset=phase;
        rank=process;
        invalid=false;
        count=0;
        events.clear();
        level=kind;
        if (kind!=Level::off && kind!=Level::wall) {
            if (kind!=Level::cpu) pmu=std::make_unique<UserCounters>();
            switches=std::make_unique<SwitchSampler>();
        }
    }
    void finish()
    {
        if (invalid || owner!=std::this_thread::get_id())
            throw std::runtime_error("invalid per-thread sample, read or owner");
        if (switches) events=switches->finish();
        switches.reset();
        pmu.reset();
        level=Level::off;
    }
};
inline Recorder recorders[2];

// In the target geometry rank 0 can poll twice (33 independent rows),
// other primaries once. A call covers ONLY the uninterrupted row loop.
// PMU reads are outside both clocks. The second pair of wall timestamps
// bounds how much the CPU reads can extend beyond the measured interval.
template<class F>
inline void observe(int id, int step, int begin, int end, const F& compute)
{
    auto& r=recorders[id];
    if (r.level==Level::off || (r.level==Level::sparse && (step&7)!=r.offset) ||
        (low_rate(r.level) && (step&15)!=r.offset)) {
        compute();
        return;
    }
    if (r.count>=r.data.size() || (r.count==0 && r.owner!=std::this_thread::get_id())) {
        r.invalid=true;
        compute();
        return;
    }
    auto& s=r.data[r.count++];
    s={step+1,begin,end,0,0,0,0,0,0,0,0,0};
    if (r.level==Level::wall) {
        s.outer=s.start=clock_ns(CLOCK_MONOTONIC);
        compute();
        s.last=s.stop=clock_ns(CLOCK_MONOTONIC);
        return;
    }
    UserCounters::Values a{},b{};
    if (r.pmu && !r.pmu->read(a)) r.invalid=true;
    s.outer=clock_ns(CLOCK_MONOTONIC);
    const Tick c0=clock_ns(CLOCK_THREAD_CPUTIME_ID);
    s.start=clock_ns(CLOCK_MONOTONIC);
    compute();
    if (r.level==Level::control || r.level==Level::pulse) {
        // Provoke on-CPU and off-CPU time separately, outside production runs.
        if (r.rank==0 && id==1 && step==(r.level==Level::pulse ? 31 : 23)) {
            // Stay in user space. Polling the thread clock here would put
            // much of this positive control in uncounted kernel code.
            volatile Tick state=1;
            for (int i=0; i<300000; ++i) state=state*1664525+1013904223;
        }
        if (r.rank==3 && id==0 && step==63 && begin==1) {
            timespec wait{0,150000};
            while (::nanosleep(&wait,&wait)<0 && errno==EINTR) {}
        }
    }
    s.stop=clock_ns(CLOCK_MONOTONIC);
    const Tick c1=clock_ns(CLOCK_THREAD_CPUTIME_ID);
    s.last=clock_ns(CLOCK_MONOTONIC);
    if (r.pmu && !r.pmu->read(b)) r.invalid=true;
    if (!c0 || c1<c0 || !s.outer) r.invalid=true;
    for (int k=1; k<=4; ++k) if (b[k]<a[k]) r.invalid=true;
    s.cpu=c1-c0;
    s.cycles=b[3]-a[3];
    s.ins=b[4]-a[4];
    s.enabled=b[1]-a[1];
    s.running=b[2]-a[2];
}
} // namespace heat2d::bench
