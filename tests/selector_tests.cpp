#include "check.hpp"
#include "../tools/accuracy_case.hpp"
#include "../tools/pair_layout.hpp"
#include "heat2d/implicit.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string_view>
#include <utility>

namespace {
using namespace heat2d;
using PC=Preconditioner;

bool cost_policy(PC pc)
{
    return pc==PC::sweep_cost || pc==PC::sweep_geometry || pc==PC::sweep_transient;
}

// Dyadic spacings keep the exact 2x and 8x thresholds independent of coordinate rounding.
Axis axis(std::string_view gaps)
{
    std::vector<double> nodes{0};
    for (char c : gaps) {
        CHECK(c=='.' || c=='2' || c=='4' || c=='8' || c=='#' || c=='@');
        const double gap=c=='.' ? 1. : c=='2' ? .5 : c=='4' ? .25 : c=='8' ? .125 : c=='#' ? 1./16 : 1./32;
        nodes.push_back(nodes.back()+gap);
    }
    return Axis(std::move(nodes));
}

struct Pattern { std::size_t count, longest, sweep=0; };

void same_layers(const Field& a, const Field& b)
{
    const int size=a.cols()*a.rows();
    CHECK(std::equal(a.current(),a.current()+size,b.current()));
    CHECK(std::equal(a.next(),a.next()+size,b.next()));
}

ImplicitReport verify_problem(PC selector, const RectilinearGrid& g, Pattern px, Pattern py,
                              PC expected, Field f, int steps, double dt, Mixed bc={}, MaterialMap map={})
{
    if (map.empty()) map.assign(f.cols()*f.rows(),{1,1,.25});
    auto fixed=f;
    constexpr double tol=1e-13;
    std::vector<ImplicitStep> chosen_history, fixed_history;
    std::vector<ResidualSample> trace;
    const bool trace_on=selector==PC::sweep_transient;
    const auto a=advance_implicit(f,steps,dt,g,map,bc,
                                  {tol,2000,selector,nullptr,&chosen_history,trace_on ? &trace : nullptr});
    const auto b=advance_implicit(fixed,steps,dt,g,map,bc,
                                  {tol,2000,expected,nullptr,&fixed_history});
    CHECK(a.chosen==expected && b.chosen==expected);
    CHECK(a.strong_x==px.count && a.run_x==px.longest);
    CHECK(a.strong_y==py.count && a.run_y==py.longest);
    CHECK(!b.geometry_used && !b.transient_used);
    if (selector!=PC::sweep_transient) CHECK(!a.transient_used);
    if (selector!=PC::sweep_geometry && selector!=PC::sweep_transient) CHECK(!a.geometry_used);
    const bool cost=cost_policy(selector);
    if (selector==PC::adaptive || cost)
        CHECK(a.sweep_x==px.sweep && a.sweep_y==py.sweep);
    if (cost && std::max(px.sweep,py.sweep)>=3) {
        CHECK(a.predicted_iter_ratio>0 && std::isfinite(a.predicted_iter_ratio));
        CHECK(a.predicted_cost_ratio>0 && std::isfinite(a.predicted_cost_ratio));
        CHECK((a.predicted_cost_ratio<1)==(expected==PC::line_xyx));
    } else {
        CHECK(a.predicted_iter_ratio==0 && a.predicted_cost_ratio==0);
    }
    CHECK(b.predicted_iter_ratio==0 && b.predicted_cost_ratio==0);
    CHECK(a.selection_ns>=a.decision_ns && a.decision_ns>=0);
    CHECK(b.selection_ns==0 && b.decision_ns==0 && !b.sweep_x && !b.sweep_y);
    CHECK(!b.strong_x && !b.strong_y && !b.run_x && !b.run_y);
    CHECK(a.iterations>0 && a.iterations==b.iterations && a.max_iterations==b.max_iterations);
    CHECK(a.max_relative_residual<=tol && a.max_relative_residual==b.max_relative_residual);
    CHECK(chosen_history.size()==static_cast<std::size_t>(steps) && fixed_history.size()==chosen_history.size());
    // Compare traced automatic runs with untraced fixed actions. Rebuilding
    // the true residual must leave PCG recurrence and restart decisions intact.
    std::size_t index=0;
    for (int i=0; i<steps; ++i) {
        CHECK(chosen_history[i].iterations==fixed_history[i].iterations);
        CHECK(chosen_history[i].relative_residual==fixed_history[i].relative_residual);
        if (!trace_on) continue;
        for (int k=1; k<=chosen_history[i].iterations; ++k) {
            const auto& sample=trace.at(index++);
            CHECK(sample.step==i+1 && sample.iteration==k);
            CHECK(std::isfinite(sample.relative) && sample.relative>=0);
            if (k==chosen_history[i].iterations) CHECK(sample.relative==fixed_history[i].relative_residual);
        }
    }
    CHECK(index==trace.size());
    same_layers(f,fixed);
    return a;
}

ImplicitReport verify_grid(PC selector, const RectilinearGrid& g, Pattern px, Pattern py,
                           PC expected, double dt=1./2048, Mixed bc={}, MaterialMap map={})
{
    Field f(g.x.size(),g.y.size());
    for (int i=0; i<f.cols()*f.rows(); ++i) f.exchange_data()[i]=10+(7*i)%13;
    return verify_problem(selector,g,px,py,expected,std::move(f),4,dt,bc,std::move(map));
}

ImplicitReport verify(PC selector, std::string_view x, std::string_view y, Pattern px, Pattern py,
                      PC expected, Mixed bc={}, MaterialMap map={})
{
    return verify_grid(selector,{axis(x),axis(y)},px,py,expected,1./64,bc,std::move(map));
}

void layouts()
{
    verify(PC::adaptive_v1,"....","....",{0,0},{0,0},PC::block_auto);
    // Lower median of 1,1,8,16 is 1. The second axis has a subthreshold link.
    verify(PC::adaptive_v1,"..8#","..4..",{2,2},{0,0},PC::block_var);
    // Same number of strong cuts, different connectivity.
    verify(PC::adaptive_v1,"#.#....#","..#..#..",{3,1},{2,1},PC::block_auto);
    verify(PC::adaptive_v1,"##.....#","..#..#..",{3,2},{2,1},PC::block_var);
    verify(PC::adaptive_v1,"###.....","..#..#..",{3,3},{2,1},PC::line_xyx);
    // Longest run wins first, then cut count. Exact ties prefer y.
    verify(PC::adaptive_v1,"##...##..",".....###",{4,2},{3,3},PC::line_yxy);
    verify(PC::adaptive_v1,"###..#..",".....###",{4,3},{3,3},PC::line_xyx);
    verify(PC::adaptive_v1,".....###","###..#..",{3,3},{4,3},PC::line_yxy);
    verify(PC::adaptive_v1,"###.....",".....###",{3,3},{3,3},PC::line_yxy);
}

void materials_and_walls()
{
    // Only the middle row has a high-conductivity patch. Its two internal
    // cuts weigh k+1 each against a median of 2 over the whole section.
    MaterialMap map(27,{1,1,.25});
    for (int i=2; i<=4; ++i) map[9+i].conductivity=8;
    verify(PC::adaptive_v1,"........","..",{0,0},{0,0},PC::block_auto,{},map);
    for (int i=2; i<=4; ++i) map[9+i].conductivity=16;
    verify(PC::adaptive_v1,"........","..",{2,2},{0,0},PC::block_var,{},map);

    // Prescribed faces are removed. Robin losses only change the diagonal.
    const Dirichlet d{20};
    const Convection c{1000,18};
    verify(PC::adaptive_v1,"###.....","......##",{2,2},{1,1},PC::block_var,{d,c,c,d});
    verify(PC::adaptive_v1,"..","..##...",{0,0},{2,2},PC::block_var,{d,d,c,{}});
    verify(PC::adaptive_v1,"###.....","..",{3,3},{0,0},PC::line_xyx,{{},c,d,d});
    verify(PC::adaptive_v1,"..","..",{0,0},{0,0},PC::block_auto,{d,d,d,d});
}

void tuned_layouts()
{
    // The same weak pair used to be invisible. Equality at 2x counts.
    verify(PC::adaptive_v1,"..44....","....44..",{0,0},{0,0},PC::block_auto);
    verify(PC::adaptive,"..44....","....44..",{2,2,0},{2,2,0},PC::block_var);
    verify(PC::adaptive,"..22....","....4...",{2,2,0},{1,1,0},PC::block_var);
    verify(PC::adaptive,".4...4..","....2...",{2,1,0},{1,1,0},PC::block_auto);
    verify(PC::adaptive,"88..88..","....44..",{4,2,2},{2,2,0},PC::block_var);
    verify(PC::adaptive,"444.....","....44..",{3,3,0},{2,2,0},PC::block_auto);
    // Only runs >=8x count for sweep priority. Isolated conductances and a
    // single large face within a triple must not determine its bottleneck.
    verify(PC::adaptive,"888.....","....44..",{3,3,3},{2,2,0},PC::line_xyx);
    verify(PC::adaptive,"888....#",".....888",{4,3,3},{3,3,3},PC::line_yxy);
    verify(PC::adaptive,"##8.....",".....888",{3,3,3},{3,3,3},PC::line_yxy);
    verify(PC::adaptive,"8884....",".....###",{4,4,3},{3,3,3},PC::line_yxy);
    verify(PC::adaptive,"888...###.....",".....888",{6,3,3},{3,3,3},PC::line_xyx);
    verify(PC::adaptive,"###.....","....8888",{3,3,3},{4,4,4},PC::line_yxy);
    verify(PC::adaptive,"888.....","......44",{2,2,2},{1,1,0},PC::block_var,
           {Dirichlet{20},Convection{1000,18},NormalGradient{},Dirichlet{20}});
    verify(PC::adaptive,"..","..",{0,0},{0,0},PC::block_auto,
           {Dirichlet{20},Dirichlet{20},Dirichlet{20},Dirichlet{20}});
}

void sweep_margin()
{
    // Separable conductivity gives three consecutive cuts with exact
    // normalized strengths kx and 8. The harmonic transition is below 2x
    // and the four background cuts set the lower median on each axis.
    for (double kx : {8.,9.,10.}) {
        MaterialMap map;
        for (int j=0; j<9; ++j)
            for (int i=0; i<9; ++i)
                map.push_back({(i<4 ? kx : 1.)*(j<4 ? 8. : 1.),1.,.25});
        verify(PC::adaptive,"........","........",{3,3,3},{3,3,3},
               kx>9 ? PC::line_xyx : PC::line_yxy,{},std::move(map));
    }
}

void sweep_cost_layouts()
{
    constexpr auto pc=PC::sweep_cost;
    constexpr Pattern chain{3,3,3}, isolated{2,1,1};
    // The cost model must leave both block paths and wall elimination intact.
    verify(pc,"..44....","....44..",{2,2,0},{2,2,0},PC::block_var);
    verify(pc,".4...4..","....2...",{2,1,0},{1,1,0},PC::block_auto);
    verify(pc,"888.....","......44",{2,2,2},{1,1,0},PC::block_var,
           {Dirichlet{20},Convection{1000,18},NormalGradient{},Dirichlet{20}});
    verify(pc,"..","..",{0,0},{0,0},PC::block_auto,
           {Dirichlet{20},Dirichlet{20},Dirichlet{20},Dirichlet{20}});

    // 8, # and @ denote 8x, 16x and 32x cuts. At 2:1 the predicted
    // iteration reduction still does not cover the extra cost of XYX.
    const auto tie=verify(pc,"888.....",".....888",chain,chain,PC::line_yxy);
    CHECK(tie.predicted_iter_ratio==1 && tie.predicted_cost_ratio>1);
    const auto mild=verify(pc,"###.....",".....888",chain,chain,PC::line_yxy);
    CHECK(mild.predicted_iter_ratio<1 && mild.predicted_cost_ratio>1);
    const auto mild_t=verify(pc,".....888","###.....",chain,chain,PC::line_yxy);
    CHECK(std::abs(mild.predicted_iter_ratio*mild_t.predicted_iter_ratio-1)<1e-12);
    const auto strong=verify(pc,"@@@.....",".....888",chain,chain,PC::line_xyx);
    const auto strong_t=verify(pc,".....888","@@@.....",chain,chain,PC::line_yxy);
    CHECK(strong.predicted_iter_ratio<mild.predicted_iter_ratio);
    CHECK(std::abs(strong.predicted_iter_ratio*strong_t.predicted_iter_ratio-1)<1e-12);

    // One connected chain competes with two separated cuts on the other axis.
    verify(pc,"888.....","..8..8..",chain,isolated,PC::line_xyx);
    verify(pc,"..8..8..","888.....",isolated,chain,PC::line_yxy);
    verify(pc,"888.....","..#..#..",chain,isolated,PC::line_yxy);
    verify(pc,"###.....","..",chain,{0,0},PC::line_xyx,{{},{},Dirichlet{20},Dirichlet{20}});
}

RectilinearGrid grid(int n, std::string_view name, int rx, int ry)
{
    return {accuracy::layout_axis(n,rx,name,false),accuracy::layout_axis(n,ry,name,true)};
}

void geometry_layouts()
{
    constexpr auto pc=PC::sweep_geometry;
    constexpr Pattern three{3,3,3}, four{4,4,4};
    // Both regressions should reverse the old decision. Only iteration
    // ratios are reciprocal under transpose, since the machine cost is fixed.
    auto corrected=[&](const RectilinearGrid& g, Pattern chain) {
        verify_grid(PC::sweep_cost,g,chain,chain,PC::line_yxy);
        const auto a=verify_grid(pc,g,chain,chain,PC::line_xyx);
        const auto b=verify_grid(pc,{g.y,g.x},chain,chain,PC::line_yxy);
        CHECK(a.geometry_used && b.geometry_used);
        CHECK(std::abs(a.predicted_iter_ratio*b.predicted_iter_ratio-1)<1e-12);
    };
    corrected(grid(28,"offset-chain",16,8),three);
    corrected(grid(32,"four-chain",24,16),four);

    // Same starts and compression, varying only the number of short gaps.
    const auto short_run=verify_grid(pc,grid(32,"run-8-8-3",16,8),three,three,PC::line_yxy);
    const auto long_run=verify_grid(pc,grid(32,"run-8-8-4",16,8),four,four,PC::line_xyx);
    CHECK(short_run.geometry_used && long_run.geometry_used);
    CHECK(long_run.predicted_iter_ratio<short_run.predicted_iter_ratio);
    // Interior grid size, halfway between two compression knots.
    CHECK(verify_grid(pc,grid(30,"run-7-7-3",20,12),three,three,PC::line_yxy).geometry_used);

    auto fallback=[&](std::string_view name, Pattern px) {
        const auto g=grid(28,name,16,8);
        const auto a=verify_grid(PC::sweep_cost,g,px,three,PC::line_yxy);
        const auto b=verify_grid(pc,g,px,three,PC::line_yxy);
        CHECK(!b.geometry_used);
        CHECK(a.predicted_iter_ratio==b.predicted_iter_ratio);
        CHECK(a.predicted_cost_ratio==b.predicted_cost_ratio);
    };
    fallback("triple",three);
    fallback("edge-chain",three);
    fallback("x-extra",{4,3,3});
    CHECK(!verify(pc,"..44....","....44..",{2,2,0},{2,2,0},PC::block_var).geometry_used);
    CHECK(!verify(pc,"###.....","..",three,{0,0},PC::line_xyx,
                  {{},{},Dirichlet{20},Dirichlet{20}}).geometry_used);
}

void transient_layouts()
{
    constexpr auto pc=PC::sweep_transient;
    constexpr Pattern three{3,3,3};
    // Keep both block strategies and the geometric fallback unchanged.
    verify(pc,"..44....","....44..",{2,2,0},{2,2,0},PC::block_var);
    verify(pc,".4...4..","....2...",{2,1,0},{1,1,0},PC::block_auto);
    const auto centered=grid(28,"triple",16,8);
    const auto baseline=verify_grid(PC::sweep_geometry,centered,three,three,PC::line_yxy);
    const auto fallback=verify_grid(pc,centered,three,three,PC::line_yxy);
    CHECK(!fallback.geometry_used && !fallback.transient_used);
    CHECK(fallback.predicted_iter_ratio==baseline.predicted_iter_ratio);
    CHECK(fallback.predicted_cost_ratio==baseline.predicted_cost_ratio);
}

void transient_modes()
{
    auto compare=[](const RectilinearGrid& g, Pattern chain, std::string_view mode, int steps, PC expected) {
        const accuracy::Problem p(g,false,false,mode);
        const auto r=verify_problem(PC::sweep_transient,g,chain,chain,expected,
                                    p.initial,steps,accuracy::end_time/steps);
        CHECK(r.geometry_used && r.transient_used);
        CHECK(r.x_energy_share>=0 && r.x_energy_share<=1);
        if (mode=="x") CHECK(r.x_energy_share>1-1e-12);
        if (mode=="y") CHECK(r.x_energy_share<1e-12);
        if (mode=="smooth") CHECK(r.x_energy_share>.4 && r.x_energy_share<.6);
    };
    const auto three=grid(30,"run-8-19-3",17,9);
    const auto four=grid(32,"four-chain",26,16);
    for (const auto mode : {"smooth","x","y"}) compare(three,{3,3,3},mode,40,PC::line_yxy);
    // Same grid and x-only mode, halving the interval between two fit
    // knots tests interpolation. Endpoints exercise both clamp limits.
    compare(three,{3,3,3},"x",42,PC::line_xyx);
    compare(three,{3,3,3},"x",28,PC::line_xyx);
    compare(three,{3,3,3},"x",64,PC::line_yxy);
    // Changing only the initial condition changes the first sweep.
    compare(four,{4,4,4},"smooth",48,PC::line_yxy);
    compare(four,{4,4,4},"y",48,PC::line_xyx);
}

void transient_domain()
{
    constexpr auto pc=PC::sweep_transient;
    constexpr double dt=accuracy::end_time/32;
    const accuracy::Problem p(grid(30,"run-8-19-3",17,9),false,false,"smooth");
    auto f=p.initial;
    const auto baseline=advance_implicit(f,32,dt,p.grid,p.map,p.bc,{1e-13,2000,PC::sweep_geometry});
    CHECK(baseline.geometry_used && !baseline.transient_used);
    CHECK(std::abs(baseline.predicted_cost_ratio-1)<=.015);
    // Vary just one eligibility condition at a time.
    auto fallback=[&](const accuracy::Problem& sample, int steps, double step, double tol) {
        auto state=sample.initial;
        const auto r=advance_implicit(state,steps,step,sample.grid,sample.map,sample.bc,{tol,2000,pc});
        CHECK(r.geometry_used && !r.transient_used && r.chosen==baseline.chosen);
        CHECK(std::abs(r.predicted_iter_ratio-baseline.predicted_iter_ratio)<1e-12);
        CHECK(std::abs(r.predicted_cost_ratio-baseline.predicted_cost_ratio)<1e-12);
    };
    fallback(p,27,accuracy::end_time/27,1e-13);
    fallback(p,65,accuracy::end_time/65,1e-13);
    fallback(p,32,dt/2,1e-13);
    fallback(p,32,dt,1e-12);
    auto changed=p;
    changed.map[100].capacity=2;
    fallback(changed,32,dt,1e-13);
    changed=p;
    changed.bc.top=NormalGradient{.25};
    fallback(changed,32,dt,1e-13);
    changed=p;
    std::fill_n(changed.initial.exchange_data(),changed.map.size(),1.);
    fallback(changed,32,dt,1e-13);

    // Smooth but outside the near-tie band.
    accuracy::Problem far(grid(30,"run-8-19-3",9,17),false,false,"smooth");
    const auto wide=advance_implicit(far.initial,32,dt,far.grid,far.map,far.bc,{1e-13,2000,pc});
    CHECK(wide.geometry_used && !wide.transient_used && wide.predicted_cost_ratio>1.015);
}

void transient_guards()
{
    constexpr auto pc=PC::sweep_transient;
    const auto g=grid(30,"run-8-19-3",17,9);
    Field f(g.x.size(),g.y.size());
    const int size=f.cols()*f.rows();
    MaterialMap map(size,{1,1,0});
    std::vector<ImplicitStep> history{{-1,-1}};
    std::vector<ResidualSample> trace{{-1,-1,-1}};
    const ImplicitOptions once{1e-13,1,pc,nullptr,&history,&trace};
    // A vanishing temperature and zero RHS on a near-tie grid must not
    // yield an invalid ratio or force a trial iteration.
    const auto zero=advance_implicit(f,32,1./2048,g,map,{},once);
    CHECK(zero.geometry_used && zero.iterations==0 && zero.max_relative_residual==0);
    CHECK(zero.predicted_cost_ratio>0 && std::isfinite(zero.predicted_cost_ratio));
    CHECK(history.size()==32 && trace.empty());
    for (const auto& s : history) CHECK(s.iterations==0 && s.relative_residual==0);
    map.assign(size,{1,1,.25});
    f.set_inside(8,19,1.);
    std::fill_n(f.next(),size,-1.);
    const auto saved=f;
    trace.push_back({-1,-1,-1});
    const auto dry=advance_implicit(f,0,1./2048,g,map,{},once);
    CHECK(!dry.iterations && history.empty() && trace.empty());
    same_layers(f,saved);
    history.push_back({-1,-1});
    must_throw<std::runtime_error>([&]{ advance_implicit(f,32,1./2048,g,map,{},once); });
    CHECK(trace.size()==1 && trace[0].step==1 && trace[0].iteration==1 && trace[0].relative>1e-13);
    CHECK(history.empty());
    same_layers(f,saved);
}

void failure(PC selector)
{
    const bool sweep=cost_policy(selector);
    const RectilinearGrid g{axis(sweep ? "..###..." : "..##.."),axis(".....")};
    Field f(g.x.size(),g.y.size());
    const int size=f.cols()*f.rows();
    f.set_inside(2,2,12);
    std::fill_n(f.next(),size,-1.);
    const auto saved=f;
    std::vector<ImplicitStep> history{{-1,-1}};
    const ImplicitOptions once{1e-13,1,selector,nullptr,&history};
    must_throw<std::runtime_error>([&]{
        advance_implicit(f,2,.125,g,MaterialMap(size,{1,1,0}),{Dirichlet{20},{},{},{}},once);
    });
    CHECK(history.empty());
    same_layers(f,saved);
}
} // namespace

int main()
{
    layouts();
    materials_and_walls();
    tuned_layouts();
    sweep_margin();
    sweep_cost_layouts();
    geometry_layouts();
    transient_layouts();
    transient_modes();
    transient_domain();
    transient_guards();
    failure(PC::adaptive_v1);
    failure(PC::adaptive);
    failure(PC::sweep_cost);
    failure(PC::sweep_geometry);
    failure(PC::sweep_transient);
    std::cout << "Adaptive selector decisions, fixed-method equivalence and failure guards passed\n";
}
