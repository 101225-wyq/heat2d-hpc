#pragma once

#include <array>
#include <cerrno>
#include <cstdint>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <vector>
#include <omp.h>
#ifdef __linux__
#include <linux/perf_event.h>
#include <sys/ioctl.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif

// Each group is attached to the thread that opened it. Call start/stop on
// the primary thread outside the measured region. Verify that thread IDs
// match the measured OpenMP team before attributing counts to worker slots.
struct TeamCounters {
private:
    using Values = std::array<std::uint64_t, 6>;
    struct Group {
        std::thread::id owner;
        Values counts{};
        int error = 0;
#ifdef __linux__
        int fd[4] = {-1, -1, -1, -1};
        std::uint64_t previous_ns = 0;

        Group() = default;
        Group(const Group&) = delete;
        Group& operator=(const Group&) = delete;
        ~Group()
        {
            for (int i = 3; i >= 0; --i)
                if (fd[i] >= 0) ::close(fd[i]);
        }

        void open_events() noexcept
        {
            constexpr int events[] = {PERF_COUNT_HW_CPU_CYCLES, PERF_COUNT_HW_INSTRUCTIONS,
                                      PERF_COUNT_HW_CACHE_REFERENCES, PERF_COUNT_HW_CACHE_MISSES};
            perf_event_attr attr{};
            attr.size = sizeof(attr);
            attr.type = PERF_TYPE_HARDWARE;
            attr.exclude_kernel = attr.exclude_hv = 1;
            attr.read_format = PERF_FORMAT_GROUP | PERF_FORMAT_TOTAL_TIME_ENABLED
                             | PERF_FORMAT_TOTAL_TIME_RUNNING;
            for (int i = 0; i < 4; ++i) {
                attr.disabled = (i == 0);
                attr.config = events[i];
                fd[i] = static_cast<int>(::syscall(SYS_perf_event_open, &attr, 0, -1,
                                                   fd[0], PERF_FLAG_FD_CLOEXEC));
                if (fd[i] < 0) {
                    error = errno;
                    return;
                }
            }
        }

        void control(unsigned long request) const
        {
            if (::ioctl(fd[0], request, PERF_IOC_FLAG_GROUP) < 0)
                throw std::system_error(errno, std::generic_category(), "perf ioctl");
        }

        void sample()
        {
            std::uint64_t data[7]{};
            ssize_t n;
            do {
                n = ::read(fd[0], data, sizeof(data));
            } while (n < 0 && errno == EINTR);
            if (n < 0)
                throw std::system_error(errno, std::generic_category(), "perf read");
            // RESET clears event counts but not total enabled/running time.
            // Every preceding sample also required equal times.
            if (n != sizeof(data) || data[0] != 4 || data[1] <= previous_ns ||
                data[1] != data[2] || !data[3] || !data[4])
                throw std::runtime_error("empty, incomplete or multiplexed thread counter group");
            counts = {data[1]-previous_ns, data[2]-previous_ns, data[3], data[4], data[5], data[6]};
            previous_ns = data[1];
        }
#endif
    };

    std::vector<Group> groups;
    enum class State { disabled, ready, active, failed };
    State state;

public:
    TeamCounters(int threads, bool enabled)
        : groups(threads > 0 ? threads : 0), state(enabled ? State::ready : State::disabled)
    {
        if (threads <= 0)
            throw std::invalid_argument("expected positive thread count");
#ifndef __linux__
        if (enabled)
            throw std::runtime_error("thread hardware counters require Linux perf_event_open");
#endif
        int actual = 0;
        Group* slots = groups.data();
        #pragma omp parallel num_threads(threads) default(none) shared(actual, slots) firstprivate(enabled)
        {
            #pragma omp master
            actual = omp_get_num_threads();
            Group& slot = slots[omp_get_thread_num()];
            slot.owner = std::this_thread::get_id();
#ifdef __linux__
            if (enabled)
                slot.open_events();
#endif
        }
        if (actual != threads)
            throw std::runtime_error("counter team size does not match requested threads");
        for (const auto& slot : groups)
            if (slot.error)
                throw std::system_error(slot.error, std::generic_category(), "perf_event_open");
    }

    TeamCounters(const TeamCounters&) = delete;
    TeamCounters& operator=(const TeamCounters&) = delete;

    void start()
    {
        if (state == State::disabled) return;
        if (state != State::ready)
            throw std::logic_error("thread counters not ready");
#ifdef __linux__
        state = State::failed;
        try {
            for (auto& g : groups) g.control(PERF_EVENT_IOC_RESET);
            for (auto& g : groups) g.control(PERF_EVENT_IOC_ENABLE);
            state = State::active;
        } catch (...) {
            groups.clear();
            throw;
        }
#endif
    }

    void stop()
    {
        if (state == State::disabled) return;
        if (state != State::active)
            throw std::logic_error("thread counters not active");
#ifdef __linux__
        state = State::failed;
        try {
            for (auto& g : groups) g.control(PERF_EVENT_IOC_DISABLE);
            for (auto& g : groups) g.sample();
            state = State::ready;
        } catch (...) {
            groups.clear();
            throw;
        }
#endif
    }

    std::thread::id owner(int i) const { return groups.at(i).owner; }
    std::array<std::uint64_t, 6> values(int i) const { return groups.at(i).counts; }
};
