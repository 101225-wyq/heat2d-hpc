#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include <iostream>
#include <initializer_list>
#include <limits>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

void require(bool ok)
{
    if (!ok) throw std::runtime_error("paired hybrid sweep mismatch");
}

void compare(World w, const Partition& part, Field& actual, Field& ref, Field& result, double& worst)
{
    for (int layer=0; layer<2; ++layer) {
        gather(w, part, actual, &result);
        if (!w.rank) {
            const double diff = max_difference(result, ref);
            require(diff <= 1e-12);
            worst = std::max(worst, diff);
        }
        actual.swap_buffers();
        ref.swap_buffers();
    }
}

// This grid crosses 4 MiB with 2x2. The discrete sine amplification
// factor is independent of the serial update code and tests both layers.
void eigenmode(World w, int team, Schedule mode = Schedule::periodic,
               Block8Timing timing = {})
{
    // Exercise the full 96-step solve on the 4x2 placement studied here.
    // N=2048 intervals leaves 2047 rows, so the partition is uneven.
    const int n = w.size==4 ? 2048 : 1024;
    const int steps = w.size==4 ? 96 : 95;
    const Diffusion rate(1.0, 0.125/(n*n), 1.0/n, 1.0/n);
    const Partition part(w, n+1, n-1);
    const Field initial = sine(n, 0);
    Field actual(n+1, part.owned+2), result(n+1, n+1);
    scatter(w,part,&initial,actual);
    std::vector<HybridTimes> stats(team);
    advance_partition<true>(actual, part, rate, steps,
                            Hybrid{team,mode,nullptr,false,nullptr,timing}, stats.data());
    // 95 steps with depth 8 consist of 11 full blocks and 4+2+1 steps.
    const int blocks = mode==Schedule::steady8 ? (steps==96 ? 12 : 13) : 23;
    for (const auto& t : stats) require(t.blocks == blocks && t.edge_mpi == 0);
    const double s = std::sin(pi/(2*n));
    const double factor = 1-8*rate.rx*s*s;
    for (int layer = 0; layer < 2; ++layer) {
        gather(w,part,actual,&result);
        if (!w.rank) {
            const double gain = std::pow(factor, steps-layer);
            double err = 0;
            for (int j=0; j<=n; ++j)
                for (int i=0; i<=n; ++i) {
                    const double delta = std::abs(result.at(i,j)-gain*initial.at(i,j));
                    require(delta <= 1e-12);
                    err = std::max(err,delta);
                }
            std::cout << "sine N=" << n << " step=" << steps-layer << " discrete_error=" << err << '\n';
        }
        actual.swap_buffers();
    }
}

void cadence(World w, int& checks, double& worst)
{
    constexpr int team = 2;
    // 128 rows at 4096 columns is exactly 4 MiB per thread. An extra
    // row on rank zero makes every rank enter the same large-slab path.
    auto exercise = [&](int cols, int ny, std::initializer_list<int> calls, bool active,
                        Block8Timing timing = {}) {
        const Partition part(w, cols, ny);
        const auto rate = experiment_rate(cols-2, ny);
        Field ref = experiment_field(cols-2, ny);
        for (int j = 1; j<=ny; ++j)
            ref.set_inside(1+j%(cols-2), j, (j%2 ? -.8 : .55) + j*.001);
        Field actual(cols,part.owned+2), result(cols,ny+2);
        scatter(w,part,&ref,actual);
        for (int count : calls) {
            const auto* expected = count%2 ? actual.next() : actual.current();
            std::vector<AdaptiveDecision> trace;
            std::vector<SplitSample> samples;
            const Hybrid plan{team,Schedule::steady8,&trace,false,&samples,timing};
            if (count%2) {
                std::vector<HybridTimes> times(team);
                advance_partition<true>(actual,part,rate,count,plan,times.data());
                require(times[0].rows+times[1].rows==1LL*part.owned*count);
                if (active) {
                    const int blocks = count/8+(count%8)/4+(count%4)/2;
                    for (const auto& t : times) require(t.blocks==blocks && t.edge_mpi==0);
                }
            } else {
                advance_partition(actual,part,rate,count,plan);
            }
            require(actual.current()==expected && trace.size()==1);
            const auto& d = trace[0];
            if (active) {
                require(d.reductions==0 && d.choice==2);
                int shift=0, prefix=0;
                std::size_t cuts=0;
                for (int step : timing.steps()) {
                    if (!step || count-step<8) break;
                    const auto& s = samples.at(cuts++);
                    require(s.before==shift && s.blocks==(step-prefix)/8);
                    prefix=step;
                    shift = adaptive::feedback_shift(part.owned,shift,s.primary,s.worker,s.exchange,true,timing.relax_cap);
                    require(s.after==shift);
                }
                require(d.shift==shift && d.prefix==prefix && samples.size()==cuts);
            } else {
                require(samples.empty() && d.prefix!=24);
            }
            advance(ref,rate,count);
            compare(w,part,actual,ref,result,worst);
            ++checks;
        }
        if (active && !timing.relax_cap && timing.steps()==Block8Timing{}.steps()) {
            // Force opposite extremes on adjacent eight-step blocks, regardless
            // of the actual machine's feedback. Exercise the shared interfaces.
            const int share = (part.owned+1)/2;
            for (int shift : {-share/4, share/8, share/4, -share/4, 0}) {
                hybrid_detail::run_blocks<false,8,true,true>(actual,part,rate,1,team,nullptr,shift);
                advance(ref,rate,8);
                compare(w,part,actual,ref,result,worst);
                ++checks;
            }
        }
    };
    const int rows = 128*w.size;
    if (w.size==2) {
        exercise(4096,rows+1,{64,65,66,67,68,69,70,71},true);
        Block8Timing relaxed;
        relaxed.relax_cap = true;
        exercise(4096,rows+1,{95,96},true,relaxed);
        exercise(4096,rows+1,{95,96},true,Block8Timing("8,16"));
        exercise(4096,rows+1,{64,71,72},true,Block8Timing("16,48,64"));
        exercise(4096,rows+1,{65},true,Block8Timing("64"));
        eigenmode(w,team,Schedule::steady8);
        eigenmode(w,team,Schedule::steady8,Block8Timing("8,16"));
    } else {
        exercise(4096,rows+1,{95,96,191},true);
        exercise(4096,rows+1,{63,192},false);
        exercise(4096,rows,{65},false);
        exercise(4098,rows-1,{65},false);
    }
}

void test(World w, int team, int nx, int ny, bool large, int& checks, double& worst)
{
    const int cols = nx+2;
    const Partition part(w, cols, ny);
    const auto rate = experiment_rate(nx, ny);
    Field seed = experiment_field(nx, ny);
    // Excite both sides of all chunk and rank boundaries, with nonuniform data.
    for (int j=1; j<=ny; ++j)
        seed.set_inside(1+j%nx, j, (j%2 ? -.8 : .55) + j*.001);
    Field initial(cols, part.owned+2), result(cols, ny+2);
    scatter(w, part, &seed, initial);
    if (large) {
        for (auto mode : {Schedule::adaptive_v31, Schedule::damped, Schedule::wave, Schedule::blend,
                          Schedule::early, Schedule::tile4, Schedule::tile8, Schedule::front4, Schedule::front8,
                          Schedule::nonnegative, Schedule::feedback, Schedule::periodic}) {
            Field actual = initial, ref = seed;
            for (int count : {64, 65, 66, 191}) {
                if (count > 65 && mode != Schedule::front4 && mode != Schedule::front8 &&
                    mode != Schedule::periodic) continue;
                const auto* old = actual.current();
                const auto* next = actual.next();
                std::vector<AdaptiveDecision> trace;
                std::vector<SplitSample> splits;
                Hybrid plan{team, mode, &trace, false, &splits};
                if (count%2) {
                    std::vector<HybridTimes> stats(team);
                    advance_partition<true>(actual,part,rate,count,plan,stats.data());
                    long long rows = 0;
                    for (const auto& t : stats) {
                        rows += t.rows;
                        require(t.compute > 0 && t.finish >= 0);
                    }
                    require(rows == 1LL*part.owned*count);
                } else {
                    advance_partition(actual,part,rate,count,plan);
                }
                require(trace.size()==1 && trace[0].prefix==4 && trace[0].choice==2 &&
                        trace[0].reductions==0 && trace[0].steps==count);
                const auto& d = trace[0];
                const int q = (part.owned+team-1)/team;
                const int raw = std::min(q/8, adaptive::transfer(part.owned,team,d.mpi,d.primary,d.worker));
                const bool damp = mode!=Schedule::wave && mode!=Schedule::adaptive_v31;
                require(d.shift==(damp ? (raw+q/16+1)/2 : raw));
                const bool once = mode==Schedule::nonnegative || mode==Schedule::feedback;
                const auto changes = mode==Schedule::periodic ? 1+((count-4)/4-3)/4 : int(once);
                require(int(splits.size())==changes);
                int last = d.shift;
                for (const auto& sample : splits) {
                    require(sample.before==last && sample.after<=q/8 && sample.after>=-q/4);
                    if (mode==Schedule::nonnegative) require(sample.after>=0);
                    last=sample.after;
                }
                require(actual.current()==(count%2 ? next : old));
                advance(ref,rate,count);
                compare(w,part,actual,ref,result,worst);
                ++checks;
            }
        }
        return;
    }

    const int q = (part.owned+team-1)/team;
    if (team==2 && ny/w.size>=128) {
        // Force both limits of the signed shift on consecutive blocks.
        Field actual = initial, ref = seed;
        for (int shift : {-q/4, q/8, -q/4, 0}) {
            hybrid_detail::run_blocks<false,4,true,true>(actual,part,rate,1,team,nullptr,shift);
            advance(ref,rate,4);
            compare(w,part,actual,ref,result,worst);
            ++checks;
        }
        return;
    }
    for (int shift : {0, q/16, q/8}) {
        Field actual = initial, ref = seed;
        auto exercise = [&](int depth, bool all_mpi_first, auto kernel) {
            for (int blocks : {0,1,2,3,8}) {
                const auto* old = actual.current();
                std::vector<HybridTimes> stats(team);
                const int steps = blocks*depth;
                kernel(actual,part,rate,blocks,team,stats.data(),shift);
                const int first = q-shift, rest = part.owned-first;
                for (int t=0; t<team; ++t) {
                    const int n = !t ? first : rest/(team-1) + (t<=rest%(team-1));
                    require(stats[t].rows==1LL*steps*n && stats[t].blocks==blocks);
                    require(std::abs(stats[t].finish-stats[t].bulk_wait-stats[t].edge_wait)<1e-9);
                    if (all_mpi_first || t) require(!stats[t].edge_mpi);
                }
                require(actual.current()==old);
                advance(ref,rate,steps);
                compare(w,part,actual,ref,result,worst);
                ++checks;
            }
        };
        using hybrid_detail::run_blocks;
        exercise(2,false,run_blocks<true>);
        exercise(2,true,run_blocks<true,2,true>);
        const int minq = ny/w.size/team;
        if (minq >= 10) {
            exercise(4,false,run_blocks<true,4,true>);
            exercise(4,true,run_blocks<true,4,true,true>);
        }
        if (minq >= 19) {
            exercise(8,false,run_blocks<true,8,true>);
            exercise(8,true,run_blocks<true,8,true,true>);
        }
    }
}
}

int main(int argc, char** argv)
{
    if (!init_funneled(&argc,&argv)) return 1;
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD,&w.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&w.size);
    try {
        const bool check_cadence = argc==3 && std::string_view(argv[2])=="cadence";
        const bool position = argc==3 && std::string_view(argv[2])=="position";
        if (argc!=2 && !check_cadence && !position) throw std::invalid_argument("expected thread count");
        const int team = parse<int>(argv[1]);
        require(team>=2 && team<=8 && w.size>=2);
        int checks=0;
        double worst=0;
        if (position) {
            require(team==2 && w.size==4);
            eigenmode(w,team,Schedule::steady8);
        } else if (check_cadence) {
            require(team==2 && (w.size==2 || w.size==3));
            cadence(w,checks,worst);
        } else {
            for (int nx : {1, 9, 66, 257})
                for (int ny : {4*team*w.size, 4*team*w.size+1, 10*team*w.size, 19*team*w.size, 33*team*w.size-1})
                    test(w,team,nx,ny,false,checks,worst);
            // A single extra row changes the shared slab estimate from 4 MiB.
            if (w.size==2 && team==2)
                test(w,team,4094,257,true,checks,worst);
            if (w.size==2 && team==2) eigenmode(w,team);
            if (team==2) test(w,team,97,129*w.size-1,false,checks,worst);
        }
        if (!w.rank)
            std::cout << "ranks=" << w.size << " threads=" << team << " checks=" << checks
                      << " max_abs_diff=" << worst << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
    }
    MPI_Finalize();
}
