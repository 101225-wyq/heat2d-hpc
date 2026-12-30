#pragma once
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <linux/perf_event.h>
#include <stdexcept>
#include <system_error>
#include <sys/ioctl.h>
#include <sys/mman.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>
#include <vector>

namespace heat2d::bench {
struct SwitchEvent {
    std::uint64_t ns;
    bool out;
    bool preempt;
};

// One fresh writable perf ring per calling thread. Enable only after mapping
// and read once after disabling. Never advance data_tail or accept a full ring.
class SwitchSampler {
    int fd_=-1;
    void* map_=MAP_FAILED;
    std::size_t bytes_=0;
    const long tid_=::syscall(SYS_gettid);
    bool finished_=false;

    void release() noexcept
    {
        if (map_!=MAP_FAILED) ::munmap(map_,bytes_);
        if (fd_>=0) ::close(fd_);
    }

public:
    SwitchSampler()
    {
        const long page=::sysconf(_SC_PAGESIZE);
        if (page<=0) throw std::runtime_error("invalid perf page size");
        bytes_=9*static_cast<std::size_t>(page);
        perf_event_attr attr{};
        attr.size=sizeof(attr);
        attr.type=PERF_TYPE_SOFTWARE;
        attr.config=PERF_COUNT_SW_DUMMY;
        attr.disabled=1;
        attr.exclude_kernel=attr.exclude_hv=1;
        attr.context_switch=1;
        attr.sample_id_all=1;
        attr.sample_type=PERF_SAMPLE_TIME;
        attr.use_clockid=1;
        attr.clockid=CLOCK_MONOTONIC;
        fd_=static_cast<int>(::syscall(SYS_perf_event_open,&attr,0,-1,-1,PERF_FLAG_FD_CLOEXEC));
        if (fd_<0) throw std::system_error(errno,std::generic_category(),"perf switches");
        map_=::mmap(nullptr,bytes_,PROT_READ|PROT_WRITE,MAP_SHARED,fd_,0);
        if (map_==MAP_FAILED || ::ioctl(fd_,PERF_EVENT_IOC_ENABLE,0)<0) {
            const int error=errno;
            release();
            throw std::system_error(error,std::generic_category(),"start switch sampler");
        }
    }
    SwitchSampler(const SwitchSampler&)=delete;
    SwitchSampler& operator=(const SwitchSampler&)=delete;
    ~SwitchSampler() { release(); }

    std::vector<SwitchEvent> finish()
    {
        if (finished_ || tid_!=::syscall(SYS_gettid))
            throw std::logic_error("finish switch sampler once on its owner thread");
        if (::ioctl(fd_,PERF_EVENT_IOC_DISABLE,0)<0)
            throw std::system_error(errno,std::generic_category(),"disable switch sampler");
        finished_=true;
        const auto* meta=static_cast<const perf_event_mmap_page*>(map_);
        const auto head=__atomic_load_n(&meta->data_head,__ATOMIC_ACQUIRE);
        // SWITCH with sample_id_all and only PERF_SAMPLE_TIME has a fixed
        // header + timestamp. A lost record may be pending in a full ring.
        struct Record { perf_event_header header; std::uint64_t ns; };
        static_assert(sizeof(Record)==16);
        if (meta->data_tail!=0 || meta->data_offset!=bytes_/9 ||
            meta->data_size!=bytes_-meta->data_offset ||
            head+sizeof(Record)>=meta->data_size || head%sizeof(Record))
            throw std::runtime_error("invalid or saturated switch ring");
        const auto* data=static_cast<const char*>(map_)+meta->data_offset;
        std::vector<SwitchEvent> events;
        events.reserve(head/sizeof(Record));
        for (std::size_t pos=0; pos<head; pos+=sizeof(Record)) {
            Record rec{};
            std::memcpy(&rec,data+pos,sizeof(rec));
            const bool out=rec.header.misc & PERF_RECORD_MISC_SWITCH_OUT;
            const bool preempt=rec.header.misc & PERF_RECORD_MISC_SWITCH_OUT_PREEMPT;
            if (rec.header.type!=PERF_RECORD_SWITCH || rec.header.size!=sizeof(rec) ||
                !rec.ns || (!out && preempt) || out!=(events.size()%2==0) ||
                (!events.empty() && rec.ns<events.back().ns))
                throw std::runtime_error("lost or unordered perf switch records");
            events.push_back({rec.ns,out,preempt});
        }
        if (events.size()%2) throw std::runtime_error("missing switch-in");
        return events;
    }
};
} // namespace heat2d::bench
