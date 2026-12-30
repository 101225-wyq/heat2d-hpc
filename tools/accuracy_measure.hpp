#pragma once
#include "accuracy_case.hpp"
#include "heat2d/implicit.hpp"
#include <chrono>

namespace accuracy {
using heat2d::AdvanceProbe;
using heat2d::Field;
using heat2d::ImplicitReport;
using Clock=std::chrono::steady_clock;

struct Observation {
    Audit audit;
    int count=0;
    Field field;
    ImplicitReport report;
    double error;
    Observation(const Problem& p, double dt, bool implicit)
        : audit(p,dt,implicit), field(p.initial), error(0) {}
};

inline void inspect(void* ctx, const Field& field, int t)
{
    auto& v=*static_cast<Observation*>(ctx);
    v.audit.observe(field,t);
    ++v.count;
}

inline void ready(void* ctx)
{
    *static_cast<Clock::time_point*>(ctx)=Clock::now();
}

inline double difference(const Field& x, const Field& y)
{
    const auto n=static_cast<std::size_t>(x.cols())*x.rows();
    double peak=0;
    for (std::size_t i=0; i<n; ++i)
        for (double delta : {x.current()[i]-y.current()[i],x.next()[i]-y.next()[i]}) {
            if (!std::isfinite(delta)) throw std::runtime_error("non-finite buffer");
            peak=std::max(peak,std::abs(delta));
        }
    return peak;
}

struct Timing {
    int id, round, position;
    long long setup, total, selection, decision;
};

template<class Run>
std::vector<Timing> measure(const Problem& p, const std::vector<Observation>& checked,
                            int rounds, Run run)
{
    const int count=static_cast<int>(checked.size());
    if ((count!=4 && count!=5 && count!=6 && count!=7 && count!=8 && count!=9 && count!=10) || rounds<0 || rounds%(count%2 ? 2*count : count))
        throw std::invalid_argument("expected complete timing blocks");
    // Williams design. Rotate 0,1,m-1,2,m-2,... to balance both position
    // and ordered neighbouring methods. Round zero is an unrotated warmup.
    std::vector<Timing> samples;
    for (int round=0; round<=rounds; ++round) {
        for (int pos=0; pos<count; ++pos) {
            // Odd designs also require all reversed rows to balance predecessors.
            const int k=(round && count%2 && ((round-1)/count)%2) ? count-1-pos : pos;
            const int offset=k%2 ? (k+1)/2 : count-k/2;
            const int id=round ? (offset+(round-1)%count)%count : pos;
            auto f=p.initial;
            Clock::time_point assembled{};
            const AdvanceProbe probe{&assembled,ready,nullptr};
            const auto start=Clock::now();
            const auto report=run(f,id,probe);
            const auto stop=Clock::now();
            const auto& v=checked[id];
            if (!(assembled>start && stop>assembled && report.iterations==v.report.iterations &&
                  report.chosen==v.report.chosen && report.strong_x==v.report.strong_x &&
                  report.strong_y==v.report.strong_y && report.run_x==v.report.run_x &&
                  report.run_y==v.report.run_y && report.sweep_x==v.report.sweep_x &&
                  report.sweep_y==v.report.sweep_y &&
                  report.geometry_used==v.report.geometry_used &&
                  report.transient_used==v.report.transient_used &&
                  report.x_energy_share==v.report.x_energy_share &&
                  report.predicted_iter_ratio==v.report.predicted_iter_ratio &&
                  report.predicted_cost_ratio==v.report.predicted_cost_ratio &&
                  report.max_relative_residual==v.report.max_relative_residual && difference(f,v.field)==0))
                throw std::runtime_error("timed run differs from the audited solve");
            if (round || !rounds)
                samples.push_back({id,round,pos,std::chrono::duration_cast<std::chrono::nanoseconds>(assembled-start).count(),
                                    std::chrono::duration_cast<std::chrono::nanoseconds>(stop-start).count(),
                                    report.selection_ns,report.decision_ns});
        }
    }
    return samples;
}
} // namespace accuracy
