#pragma once
// Linux diagnostic only. Keep procfs traversal off all eight solver CPUs.
#include "mixed_cpu_probe.hpp"
#include <atomic>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

namespace heat2d::bench {
class IrqWatch {
    using Values=std::array<Tick,7>; // HVS, HYP, CAL, RES, other hard, timer soft, other soft
    struct Snapshot {
        Tick begin=0, middle=0, end=0;
        std::array<Values,8> cpu{};
    };
    std::vector<Snapshot> rows;
    std::atomic<bool> stop{false}, ready{false};
    std::exception_ptr failure;
    std::thread helper;

    static void sample(std::ifstream& file, Snapshot& row, bool soft)
    {
        file.clear();
        file.seekg(0);
        std::string line;
        std::getline(file,line);
        std::istringstream header(line);
        for (int i=0; i<=14; ++i) {
            std::string cpu;
            if (!(header>>cpu) || cpu!="CPU"+std::to_string(i))
                throw std::runtime_error("unexpected proc CPU order");
        }
        int seen=0;
        while (std::getline(file,line)) {
            std::istringstream in(line);
            std::string label;
            if (!(in>>label) || label=="ERR:" || label=="MIS:") continue;
            const int field=soft ? (label=="TIMER:" ? 5 : 6) :
                label=="HVS:" ? 0 : label=="HYP:" ? 1 :
                label=="CAL:" ? 2 : label=="RES:" ? 3 : 4;
            seen|=1<<field;
            for (int i=0; i<=14; ++i) {
                Tick count{};
                if (!(in>>count)) throw std::runtime_error("missing per-CPU count");
                if (!(i%2)) row.cpu[i/2][field]+=count;
            }
        }
        if (file.bad() || seen!=(soft ? 96 : 31))
            throw std::runtime_error("requires WSL Hyper-V and softirq counters");
    }
    void observe()
    {
        try {
            cpu_set_t cpu;
            CPU_ZERO(&cpu);
            CPU_SET(30,&cpu);
            if (::sched_setaffinity(0,sizeof(cpu),&cpu) || ::sched_getcpu()!=30)
                throw std::runtime_error("observer requires CPU 30");
            std::ifstream hard("/proc/interrupts"), soft("/proc/softirqs");
            rows.reserve(128);
            for (;;) {
                const bool last=stop.load(std::memory_order_acquire);
                if (rows.size()==4096) throw std::runtime_error("observer capacity exceeded");
                auto& row=rows.emplace_back();
                row.begin=clock_ns(CLOCK_MONOTONIC);
                sample(hard,row,false);
                row.middle=clock_ns(CLOCK_MONOTONIC);
                sample(soft,row,true);
                row.end=clock_ns(CLOCK_MONOTONIC);
                ready.store(true,std::memory_order_release);
                if (last) break;
            }
        } catch (...) {
            failure=std::current_exception();
            ready.store(true,std::memory_order_release);
        }
    }

public:
    explicit IrqWatch(const std::array<int,8>& cpus)
    {
        for (int i=0; i<8; ++i)
            if (cpus[i]!=2*i) throw std::invalid_argument("requires original CPU order");
        helper=std::thread([this]{ observe(); });
        while (!ready.load(std::memory_order_acquire)) std::this_thread::yield();
    }
    void join()
    {
        stop.store(true,std::memory_order_release);
        if (helper.joinable()) helper.join();
    }
    ~IrqWatch() { join(); }
    void emit(std::ostream& out) const
    {
        if (failure) std::rethrow_exception(failure);
        for (const auto& row : rows) {
            out<<"irq,"<<row.begin<<','<<row.middle<<','<<row.end;
            for (const auto& cpu : row.cpu)
                for (Tick value : cpu) out<<','<<value;
            out<<'\n';
        }
    }
};
} // namespace heat2d::bench
