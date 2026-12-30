#include "accuracy_measure.hpp"
#include "pair_layout.hpp"
#include "../src/tile_preconditioner.hpp"
#include "../src/variable_tile_preconditioner.hpp"
#include "heat2d/case.hpp"
#include <array>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string_view>
#include <utility>

namespace {
using namespace heat2d;
using namespace accuracy;
constexpr std::array methods{Preconditioner::none, Preconditioner::jacobi,
                             Preconditioner::line_x, Preconditioner::line_y,
                             Preconditioner::line_add, Preconditioner::line_xyx,
                             Preconditioner::line_yxy, Preconditioner::block_xy,
                             Preconditioner::block_auto, Preconditioner::block_var,
                             Preconditioner::adaptive, Preconditioner::adaptive_v1,
                             Preconditioner::sweep_cost, Preconditioner::sweep_geometry,
                             Preconditioner::sweep_transient};
constexpr std::array labels{"none","jacobi","line-x","line-y",
                            "line-add","line-xyx","line-yxy","block-xy","block-auto","block-var","adaptive","adaptive-v1","sweep-cost","sweep-geometry","sweep-transient"};
constexpr std::array transposed{0,1,3,2,4,6,5,7,8,9,10,11,12,13,14};
// Include the unpreconditioned reference and both orientations of the sweep.
constexpr std::array selection{0,8,9,5,6,10};
constexpr std::array cost{0,5,6,10,12};
constexpr std::array transient{5,6,13,14};
constexpr std::array geometry{0,5,6,12,13};
constexpr std::array tuning{0,8,9,5,6,11,10};

int method_index(int count, int id, bool spatial)
{
    if (spatial && count==4) return transient.at(id);
    if (spatial) return geometry.at(id);
    if (count==static_cast<int>(cost.size())) return cost.at(id);
    if (count==static_cast<int>(tuning.size())) return tuning.at(id);
    return count==static_cast<int>(selection.size()) ? selection.at(id) : id;
}

const char* label(Preconditioner pc)
{
    for (std::size_t i=0; i<methods.size(); ++i)
        if (methods[i]==pc) return labels[i];
    throw std::logic_error("unknown preconditioner");
}

struct Diagnostics {
    std::vector<ImplicitStep> history;
    std::vector<ResidualSample> trace;
    double transpose_delta=0, field_delta=0;
};

void check(const Observation& v, int steps, double budget, double tol)
{
    const auto& a=v.audit;
    if (!(v.count==steps && v.error<=budget && v.report.max_relative_residual<=tol &&
          a.node<1e-12 && a.region<1e-12 && a.global<1e-12 && a.cumulative<1e-11)) {
        std::cerr << "error=" << v.error << " node=" << a.node << " region=" << a.region
                  << " global=" << a.global << " cumulative=" << a.cumulative << '\n';
        throw std::runtime_error("accuracy or energy gate failed before timing");
    }
}

double transpose_difference(const Field& f, const Field& twin)
{
    double peak=0;
    for (int j=0; j<f.rows(); ++j) {
        for (int i=0; i<f.cols(); ++i) {
            const auto p=static_cast<std::size_t>(j)*f.cols()+i;
            const auto q=static_cast<std::size_t>(i)*twin.cols()+j;
            for (double d : {f.current()[p]-twin.current()[q], f.next()[p]-twin.next()[q]}) {
                if (!std::isfinite(d)) throw std::runtime_error("invalid transposed field");
                peak=std::max(peak,std::abs(d));
            }
        }
    }
    return peak;
}

// Optional audit exports are outside every timed interval.
void export_audit(const std::filesystem::path& dir, const std::vector<Observation>& checks,
                  const std::vector<Diagnostics>& details, bool spatial, double tolerance)
{
    std::ofstream history(dir/"history.csv"), fields(dir/"fields.csv");
    for (auto* s : {&history,&fields}) {
        s->exceptions(std::ios::failbit | std::ios::badbit);
        *s << std::setprecision(17);
    }
    const bool traced=spatial && details.size()==4;
    history << "method,step,iterations,residual";
    if (traced) history << ",first,penultimate,first_crossing";
    history << '\n';
    fields << "method,current,previous\n";
    for (std::size_t id=0; id<details.size(); ++id) {
        const auto name=labels[method_index(static_cast<int>(details.size()),id,spatial)];
        int step=0;
        std::size_t start=0;
        const auto& trace=details[id].trace;
        for (const auto& s : details[id].history) {
            history << name << ',' << ++step << ',' << s.iterations << ',' << s.relative_residual;
            if (traced) {
                if (s.iterations<2) throw std::runtime_error("expected at least two iterations for trace");
                const auto end=start+s.iterations;
                int first=0;
                for (auto j=start; j<end; ++j) {
                    const auto& point=trace.at(j);
                    if (point.step!=step || point.iteration!=static_cast<int>(j-start+1) ||
                        !std::isfinite(point.relative)) throw std::runtime_error("invalid true residual trace");
                    if (!first && point.relative<=tolerance) first=point.iteration;
                }
                if (!first || trace[end-1].relative!=s.relative_residual)
                    throw std::runtime_error("inconsistent true residual trace");
                history << ',' << trace[start].relative << ',' << trace[end-2].relative << ',' << first;
                start=end;
            }
            history << '\n';
        }
        if (start!=trace.size()) throw std::runtime_error("extra true residual samples");
        const auto& f=checks[id].field;
        const auto size=static_cast<std::size_t>(f.cols())*f.rows();
        for (std::size_t i=0; i<size; ++i)
            fields << name << ',' << f.current()[i] << ',' << f.next()[i] << '\n';
    }
    fields.close();
    history.close();
}

void export_starts(const std::filesystem::path& path, const detail::TilePartition& tiles)
{
    std::ofstream file(path);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << "axis,start\n";
    for (auto i : tiles.x_starts()) file << "x," << i << '\n';
    for (auto j : tiles.y_starts()) file << "y," << j << '\n';
    file.close();
}

void bench(int count, std::string_view mode, std::string_view initial, std::string_view layout, int nx, int ny, int rx, int ry, int steps, double budget, double tol, int rounds,
           const std::filesystem::path& out)
{
    if (nx<2 || ny<2 || rx<1 || ry<1 || steps<1 || rounds<0 || rounds%(count%2 ? 2*count : count) ||
        !(budget>0 && std::isfinite(budget)) || !(tol>0 && tol<1))
        throw std::invalid_argument("invalid grid, tolerance, step count or timing block");
    const bool study=mode=="transient";
    const bool spatial=mode=="geometry" || study;
    const bool compare_cost=study || count==static_cast<int>(cost.size());
    const bool profiles=compare_cost || count==6 || count==7;
    const bool rotate=layout=="last" || layout=="right-two";
    const Problem p=[&] {
        if (layout.empty()) return Problem(nx,ny,rx,ry);
        // Keep x in its own scope if validation of the second axis throws.
        auto x=layout_axis(nx,rx,layout,false);
        auto y=layout_axis(ny,ry,layout,true);
        return Problem({std::move(x),std::move(y)},false,rotate,initial);
    }();
    const Problem twin({p.grid.y,p.grid.x},true,rotate,initial);
    const double dt=end_time/steps;
    std::vector<Observation> checks;
    checks.reserve(count);
    std::vector<Diagnostics> details(count);
    // Historical six-method exports used "adaptive" for the V1 column.
    auto resolve=[&](int index) {
        const auto pc=methods[index];
        return mode=="select-v1" && pc==Preconditioner::adaptive ? Preconditioner::adaptive_v1 : pc;
    };
    auto validate=[&](const Problem& problem, Observation& v, Preconditioner method,
                      std::vector<ImplicitStep>* history, std::vector<ResidualSample>* trace=nullptr) {
        const AdvanceProbe probe{&v,nullptr,inspect};
        v.report=advance_implicit(v.field,steps,dt,problem.grid,problem.map,problem.bc,
                                  {tol,2000,method,&probe,history,trace});
        v.error=problem.error(v.field);
        check(v,steps,budget,tol);
    };
    for (std::size_t id=0; id<details.size(); ++id) {
        auto& v=checks.emplace_back(p,dt,true);
        auto& d=details[id];
        const auto index=method_index(count,id,spatial);
        validate(p,v,resolve(index),&d.history,study && !out.empty() ? &d.trace : nullptr);
        if (methods[index]==Preconditioner::adaptive || methods[index]==Preconditioner::adaptive_v1 ||
            methods[index]==Preconditioner::sweep_cost || methods[index]==Preconditioner::sweep_geometry ||
            methods[index]==Preconditioner::sweep_transient) {
            if (compare_cost && v.report.chosen!=Preconditioner::line_xyx &&
                v.report.chosen!=Preconditioner::line_yxy)
                throw std::invalid_argument("cost mode requires a grid that triggers a sweep");
            // Compare the actual run to a separately constructed fixed action.
            const auto fixed=std::find_if(checks.begin(),checks.end()-1,[&](const auto& old) {
                return old.report.chosen==v.report.chosen;
            });
            if (fixed==checks.end()-1 || difference(fixed->field,v.field)!=0 ||
                fixed->report.iterations!=v.report.iterations ||
                fixed->report.max_relative_residual!=v.report.max_relative_residual)
                throw std::runtime_error("automatic selection differs from fixed action");
        }
        Observation reversed(twin,dt,true);
        validate(twin,reversed,resolve(transposed[index]),nullptr);
        d.transpose_delta=transpose_difference(v.field,reversed.field);
        d.field_delta=difference(v.field,checks.front().field);
        if (d.history.size()!=static_cast<std::size_t>(steps) ||
            d.transpose_delta>=1e-9 || d.field_delta>=1e-9)
            throw std::runtime_error("inconsistent time history, transpose or preconditioner result");
    }

    const auto samples=measure(p,checks,rounds,[&](Field& f, int id, const AdvanceProbe& probe) {
        return advance_implicit(f,steps,dt,p.grid,p.map,p.bc,{tol,2000,resolve(method_index(count,id,spatial)),&probe});
    });
    if (!out.empty()) {
        export_audit(out,checks,details,spatial,tol);
        if (count==9 || count==10) {
            const auto a=detail::assemble_implicit(p.grid,p.map,p.bc,dt);
            export_starts(out/"pairs.csv",detail::TilePreconditioner(a,nx+1,true));
            if (count==10)
                export_starts(out/"segments.csv",detail::VariableTilePreconditioner(a,nx+1));
        }
    }
    if (!layout.empty()) std::cout << "layout,";
    std::cout << std::setprecision(17)
              << "nx,ny,rx,ry,steps,budget,rtol,method,round,position,setup_ns,total_ns,error,"
                 "iterations,max_iter,residual,node,region,global,cumulative,field_delta,transpose_delta";
    if (profiles) std::cout << ",chosen,strong_x,strong_y,run_x,run_y,selection_ns,decision_ns";
    if (compare_cost || count==7) std::cout << ",sweep_x,sweep_y";
    if (compare_cost) std::cout << ",predicted_iter_ratio,predicted_cost_ratio";
    if (spatial) std::cout << ",geometry_used";
    if (study) std::cout << ",mode,transient_used,x_energy_share";
    std::cout << '\n';
    for (const auto& s : samples) {
        const auto& v=checks[s.id];
        const auto& d=details[s.id];
        const auto& a=v.audit;
        if (!layout.empty()) std::cout << layout << ',';
        std::cout << nx << ',' << ny << ',' << rx << ',' << ry << ',' << steps << ',' << budget
                  << ',' << tol << ',' << labels[method_index(count,s.id,spatial)] << ',' << s.round << ',' << s.position
                  << ',' << s.setup << ',' << s.total << ',' << v.error << ',' << v.report.iterations
                  << ',' << v.report.max_iterations << ',' << v.report.max_relative_residual << ','
                  << a.node << ',' << a.region << ',' << a.global << ',' << a.cumulative << ','
                  << d.field_delta << ',' << d.transpose_delta;
        if (profiles) {
            const auto& r=v.report;
            std::cout << ',' << label(r.chosen) << ',' << r.strong_x << ',' << r.strong_y
                      << ',' << r.run_x << ',' << r.run_y << ',' << s.selection << ',' << s.decision;
            if (compare_cost || count==7) std::cout << ',' << r.sweep_x << ',' << r.sweep_y;
            if (compare_cost)
                std::cout << ',' << r.predicted_iter_ratio << ',' << r.predicted_cost_ratio;
            if (spatial) std::cout << ',' << r.geometry_used;
            if (study) std::cout << ',' << initial << ',' << r.transient_used << ',' << r.x_energy_share;
        }
        std::cout << '\n';
    }
}
} // namespace

int main(int argc, char** argv)
{
    try {
        const std::string_view mode=argc>1 ? argv[1] : "";
        const bool legacy=mode=="select-v1";
        const int count=mode=="cost" || mode=="geometry" ? 5 : mode=="tune" ? 7 : mode=="select" || legacy ? 6 :
                        mode=="var" ? 10 : mode=="pair" ? 9 : mode=="dual" ? 8 : 4;
        std::string_view layout, initial="mix";
        if (mode=="transient") {
            if (argc<4 || !*argv[2] || !*argv[3]) throw std::invalid_argument("expected initial mode and layout");
            initial=argv[2];
            layout=argv[3];
            argc-=3;
            argv+=3;
        } else if (count>=9 || (count>=5 && count<=7)) {
            if (argc<3 || !*argv[2]) throw std::invalid_argument("expected layout");
            layout=argv[2];
            argc-=2;
            argv+=2;
        } else if (mode=="dual") {
            ++argv;
            --argc;
        }
        if (argc!=9 && argc!=10)
            throw std::invalid_argument("expected [dual | pair layout | var layout | select layout | select-v1 layout | tune layout | cost layout | geometry layout | transient initial layout] nx ny rx ry steps budget rtol rounds [audit_directory]");
        bench(count,mode,initial,layout,parse<int>(argv[1]),parse<int>(argv[2]),parse<int>(argv[3]),parse<int>(argv[4]),
              parse<int>(argv[5]),parse<double>(argv[6]),parse<double>(argv[7]),parse<int>(argv[8]),
              argc==10 ? argv[9] : "");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
