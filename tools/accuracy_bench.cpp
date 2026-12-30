#include "accuracy_measure.hpp"
#include "heat2d/case.hpp"
#include "heat2d/implicit.hpp"
#include <array>
#include <iostream>

namespace {
using namespace heat2d;
using namespace accuracy;
constexpr std::array<const char*,4> names{"explicit","none","jacobi","line-x"};
constexpr Preconditioner pc[]={Preconditioner::none,Preconditioner::none,
                                Preconditioner::jacobi,Preconditioner::line_x};

ImplicitReport run(const Problem& p, Field& f, int id, int steps, double tol, const AdvanceProbe& probe)
{
    const double dt=end_time/steps;
    if (id) return advance_implicit(f,steps,dt,p.grid,p.map,p.bc,{tol,2000,pc[id],&probe});
    advance_material(f,steps,dt,p.grid,p.map,p.bc,&probe);
    return {};
}

void bench(int nx, int ny, int ratio, int implicit_steps, double budget, double tol, int rounds, bool matched)
{
    if (nx<2 || ny<2 || ratio<1 || implicit_steps<1 || rounds<0 || rounds%4 ||
        !(budget>0 && std::isfinite(budget)) || !(tol>0 && tol<1))
        throw std::invalid_argument("expected positive parameters and complete four-round blocks");
    const Problem p(nx,ny,ratio);
    const double limit=material_dt_limit(p.grid,p.map,p.bc);
    const double count=std::ceil(end_time/limit);
    if (count>=std::numeric_limits<int>::max()) throw std::invalid_argument("too many explicit steps");
    int fe=static_cast<int>(count);
    while (end_time/fe>limit) ++fe;
    while (fe>1 && end_time/(fe-1)<=limit) --fe;
    auto steps=[&](int id) { return id ? implicit_steps : fe; };
    std::vector<Observation> checked;
    checked.reserve(4);
    double pc_delta=0;
    for (int id=0; id<4; ++id) {
        auto& v=checked.emplace_back(p,end_time/steps(id),id!=0);
        v.report=run(p,v.field,id,steps(id),tol,{&v,nullptr,inspect});
        v.error=p.error(v.field);
        const auto& a=v.audit;
        if (id>1) pc_delta=std::max(pc_delta,difference(v.field,checked[1].field));
        if (matched && id && !(std::abs(v.error/checked.front().error-1)<=.05))
            throw std::runtime_error("temperature errors differ by more than five percent");
        if (!(v.count==steps(id) && v.error<=budget && v.report.max_relative_residual<=tol &&
              a.node<1e-12 && a.region<1e-12 && a.global<1e-12 && a.cumulative<1e-11 && pc_delta<1e-9)) {
            std::cerr << names[id] << " steps=" << v.count << " error=" << v.error
                      << " node=" << a.node << " region=" << a.region << " global=" << a.global
                      << " cumulative=" << a.cumulative << " pc_delta=" << pc_delta << '\n';
            throw std::runtime_error("accuracy or energy gate failed before timing");
        }
    }

    const auto samples=measure(p,checked,rounds,[&](Field& f, int id, const AdvanceProbe& probe) {
        return run(p,f,id,steps(id),tol,probe);
    });
    std::cout << std::setprecision(17)
              << "nx,ny,ratio,budget,rtol,round,position,method,steps,limit,error,iterations,max_iter,residual,"
                 "node,region,global,cumulative,pc_delta,setup_ns,total_ns\n";
    for (const auto& sample : samples) {
        const int id=sample.id;
        const auto& v=checked[id];
        const auto& a=v.audit;
        std::cout << nx << ',' << ny << ',' << ratio << ',' << budget << ',' << tol << ','
                  << sample.round << ',' << sample.position << ',' << names[id] << ',' << steps(id)
                  << ',' << limit << ',' << v.error << ',' << v.report.iterations << ','
                  << v.report.max_iterations << ',' << v.report.max_relative_residual << ','
                  << a.node << ',' << a.region << ',' << a.global << ',' << a.cumulative << ','
                  << pc_delta << ',' << sample.setup << ',' << sample.total << '\n';
    }
}
} // namespace

int main(int argc, char** argv)
{
    try {
        const bool matched=argc==9 && std::string_view(argv[8])=="matched";
        if (argc!=8 && !matched)
            throw std::invalid_argument("expected nx ny ratio be_steps error_budget rtol rounds [matched]");
        bench(parse<int>(argv[1]),parse<int>(argv[2]),parse<int>(argv[3]),parse<int>(argv[4]),
              parse<double>(argv[5]),parse<double>(argv[6]),parse<int>(argv[7]),matched);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
