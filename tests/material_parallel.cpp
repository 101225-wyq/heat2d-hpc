#include "material_parallel_heat.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string_view>
#include <utility>
#ifdef HEAT2D_MATERIAL_MPI
#include "heat2d/mixed_mpi.hpp"
#include <mpi.h>
#include <optional>
#include <type_traits>
#else
#include "heat2d/material_omp.hpp"
#include <omp.h>
#endif

namespace {
using namespace heat2d;
int rank=0, workers=1;
#ifdef HEAT2D_MATERIAL_MPI
constexpr auto backend="mpi";
using distributed::MaterialOperator;
using distributed::MaterialPolicy;
bool use_operator=false;
MaterialPolicy policy=MaterialPolicy::base;
bool deferred()
{
    return policy==MaterialPolicy::batch || policy==MaterialPolicy::both;
}
#else
constexpr auto backend="omp";
#endif

struct Differences {
    double current=0, previous=0;
    int pairs=0;
    void compare(const Field& ref, const Field& f)
    {
        for (int p=0; p<ref.cols()*ref.rows(); ++p) {
            const auto a=std::abs(ref.current()[p]-f.current()[p]);
            const auto b=std::abs(ref.next()[p]-f.next()[p]);
            CHECK(a<=1e-12 && b<=1e-12);
            current=std::max(current,a);
            previous=std::max(previous,b);
        }
        ++pairs;
    }
    void merge(const Differences& other)
    {
        current=std::max(current,other.current);
        previous=std::max(previous,other.previous);
        pairs+=other.pairs;
    }
};

Field initial(const RectilinearGrid& grid)
{
    Field f(grid.x.size(),grid.y.size());
    for (int j=0; j<f.rows(); ++j) {
        for (int i=0; i<f.cols(); ++i) {
            const int p=j*f.cols()+i;
            f.exchange_data()[p]=20+i-.5*j+(3*i+7*j)%5;
            f.next()[p]=-100-p;
        }
    }
    return f;
}

// Scatter both layers only once. Later advances continue the distributed state.
struct Run {
    Field result;
#ifdef HEAT2D_MATERIAL_MPI
    distributed::MixedSlab slab;
    std::optional<MaterialOperator> frozen;
    // Opt in only for a sequence with constant physical inputs. Guards
    // and recovery change the inputs, so they reassemble on each call.
    void freeze(double dt, const RectilinearGrid& grid, const MaterialMap& map, const Mixed& bc)
    {
        if (use_operator) frozen.emplace(slab.prepare_material(dt,grid,rank ? nullptr : &map,bc));
    }
    explicit Run(const Field& f) : result(f), slab(f.cols(),f.rows())
    {
        slab.scatter(rank ? nullptr : &result);
    }
    void gather() { slab.gather(rank ? nullptr : &result); }
#else
    explicit Run(const Field& f) : result(f) {}
    void gather() {}
#endif
    void solve(int steps, double dt, const RectilinearGrid& grid, const MaterialMap& map,
               const Mixed& bc, NonuniformProfile* profile=nullptr)
    {
#ifdef HEAT2D_MATERIAL_MPI
        distributed::MaterialTrace trace;
        if (use_operator) {
            const auto op=frozen ? *frozen : slab.prepare_material(dt,grid,rank ? nullptr : &map,bc);
            slab.advance_material(steps,op,profile,profile ? &trace : nullptr);
        } else {
            slab.advance_material(steps,dt,grid,rank ? nullptr : &map,bc,profile,policy,profile ? &trace : nullptr);
        }
        if (profile) {
            CHECK(trace.size()==static_cast<std::size_t>(steps));
            std::int64_t halo=0, compute=0, reduce=0;
            for (int t=0; t<steps; ++t) {
                const auto& [start,ready,computed,end]=trace[t];
                CHECK(start<=ready && ready<=computed && computed<=end);
                if (t) CHECK(trace[t-1][3]<=start);
                if (deferred() && (t+1)%8 && t+1<steps) CHECK(computed==end);
                halo+=ready-start;
                compute+=computed-ready;
                reduce+=end-computed;
            }
            CHECK(std::abs(profile->halo-1e-9*halo)<1e-10);
            CHECK(std::abs(profile->compute-1e-9*compute)<1e-10);
            CHECK(std::abs(profile->reduce-1e-9*reduce)<1e-10);
            CHECK(profile->checkpoint>=0 && std::isfinite(profile->checkpoint));
            if (!deferred()) CHECK(profile->checkpoint==0);
        }
#else
        CHECK(advance_material_omp(result,steps,dt,grid,map,bc,profile)==workers);
#endif
    }

    void compare(Differences& diff, Field& ref, int steps, double dt, const RectilinearGrid& grid,
                 const MaterialMap& map, const Mixed& bc, NonuniformProfile* profile=nullptr)
    {
        solve(steps,dt,grid,map,bc,profile);
        gather();
        if (rank==0) {
            advance_material(ref,steps,dt,grid,map,bc);
            diff.compare(ref,result);
        }
    }
};

void all_walls(Differences& report, int rows)
{
    const RectilinearGrid g{Axis::stretched(8,1.25,-.42),Axis::stretched(rows-1,.75,.55)};
    auto wall=[](int code, int side)->Boundary {
        if (code%3==0) return Dirichlet{32};
        if (code%3==1) return NormalGradient{side-2.5};
        return Convection{2.*side,8.25*side};
    };
    MaterialMap map;
    for (int p=0; p<9*rows; ++p)
        map.push_back({1.+p%5,2.+(7*p)%9,(11*p)%13-6.});
    for (int code=0; code<81; ++code) {
        const Mixed bc{wall(code,1),wall(code/3,2),wall(code/9,3),wall(code/27,4)};
        const double dt=material_dt_limit(g,map,bc);
        Field ref=initial(g);
        Run parallel(ref);
#ifdef HEAT2D_MATERIAL_MPI
        parallel.freeze(dt,g,map,bc);
#endif
        for (int steps : {0,1,2,7,16}) parallel.compare(report,ref,steps,dt,g,map,bc);
    }
}

void heat(Differences& total, std::string_view name, const Mixed& bc)
{
    constexpr int cols=9, steps=100;
    const int rows=name=="single" ? 5 : 11;
    const int parts=std::min(workers,rows);
    const int edge=parts==1 ? rows/2 : (rows+parts-1)/parts;
    const RectilinearGrid g{Axis::stretched(cols-1,1.25,.3),Axis::stretched(rows-1,.75,-.42)};
    const auto in_second=[&](int i, int j) {
        if (name=="aligned") return j>=edge;
        if (name=="shifted") return j>=edge+1;
        if (name=="crossing") return i>=cols/2;
        if (name=="enclosed") return i>=2 && i<cols-2 && j>=2 && j<rows-2;
        if (name=="stairs") return j>=edge+i%3-1;
        CHECK(name=="single");
        return (i+j)%2!=0;
    };
    MaterialMap map;
    const bool sources=name!="crossing";
    for (int j=0; j<rows; ++j)
        for (int i=0; i<cols; ++i)
            map.push_back(in_second(i,j) ? Material{8,3,sources ? -5. : 0.}
                                        : Material{1,2,sources ? 12. : 0.});
    const double dt=.8*material_dt_limit(g,map,bc);
    Field ref=initial(g);
    Run test(ref), batch(ref), split(ref);
#ifdef HEAT2D_MATERIAL_MPI
    test.freeze(dt,g,map,bc);
    split.freeze(dt,g,map,bc);
#endif
    Differences d;
    material_audit::Balance q(rows,parts);
    for (int t=0; t<steps; ++t) {
        test.compare(d,ref,1,dt,g,map,bc);
        if (rank==0) q.observe(test.result,g,map,bc,dt);
    }
    NonuniformProfile profile;
    batch.solve(steps,dt,g,map,bc,&profile);
    batch.gather();
    for (double t : {profile.setup,profile.compute,profile.wait,profile.halo,profile.reduce})
        CHECK(t>=0 && std::isfinite(t));
    for (int n : {13,36,51}) split.solve(n,dt,g,map,bc);
    split.gather();
    if (rank!=0) return;
    d.compare(ref,batch.result);
    d.compare(ref,split.result);
    total.merge(d);
    CHECK(q.node<1e-12L && q.region<1e-12L && q.slab<1e-12L);
    CHECK(q.step<1e-12L && q.cumulative<1e-11L && q.interface_heat>0);
    CHECK(parts>1 ? q.cut_heat>0 : q.cut_heat==0);
    if (parts==1 || name=="shifted" || name=="crossing") CHECK(q.overlap_heat==0);
    else if (name!="enclosed") CHECK(q.overlap_heat>0);
    if (!sources) CHECK(q.input==0 && q.output==0);
    if (std::holds_alternative<Dirichlet>(bc.left)) CHECK(q.thermostat>0);
    std::cout << backend << ',' << workers << ',' << name << ',' << cols << ',' << rows
              << ',' << parts << ',' << steps << ',' << dt << ',' << d.current << ',' << d.previous
              << ',' << q.node << ',' << q.region << ',' << q.slab << ',' << q.step << ',' << q.cumulative
              << ',' << q.interface_heat << ',' << q.cut_heat << ',' << q.overlap_heat << ',' << q.input
              << ',' << q.output << ',' << q.thermostat << '\n';
}

// Exact 1-D thermal-resistance solution crossing the first partition cut.
// The endpoint rows are prescribed and the side walls are insulated.
void steady(Differences& report)
{
    constexpr int cols=7, rows=11;
    const RectilinearGrid g{Axis::stretched(cols-1,1.25,.32),Axis::stretched(rows-1,1,-.4)};
    const int edge=workers==1 ? rows/2 : (rows+workers-1)/workers;
    const double mid=(g.y.node(edge-1)+g.y.node(edge))/2;
    const double flux=1/(mid+(1-mid)/1000.);
    const Mixed bc{NormalGradient{},NormalGradient{},Dirichlet{1},Dirichlet{0}};
    Field ref(cols,rows);
    MaterialMap map;
    for (int j=0; j<rows; ++j) {
        const double y=g.y.node(j);
        for (int i=0; i<cols; ++i) {
            map.push_back(j<edge ? Material{1,2,0} : Material{1000,4,0});
            ref.exchange_data()[j*cols+i]=j<edge ? 1-y*flux : (1-y)*flux/1000.;
        }
    }
    const auto exact=ref;
    Run test(ref);
    test.compare(report,ref,64,.8*material_dt_limit(g,map,bc),g,map,bc);
    if (rank) return;
    long double max_flux=0, max_temp=0;
    for (int j=0; j<rows; ++j) {
        for (int i=0; i<cols; ++i) {
            const int p=j*cols+i;
            const long double t=test.result.current()[p];
            material_audit::record(max_temp,t-exact.current()[p]);
            if (j) {
                const auto loss=material_audit::resistance(g.y.node(j-1),g.y.node(j),
                                                          map[p-cols].conductivity,map[p].conductivity);
                const auto computed=(test.result.current()[p-cols]-t)/loss;
                material_audit::record(max_flux,computed/flux-1);
            }
        }
    }
    CHECK(max_temp<1e-12L && max_flux<1e-11L);
    std::cerr << "steady_max_temp=" << max_temp << " steady_relative_flux=" << max_flux << '\n';
}

void guards(Differences& report)
{
    const RectilinearGrid g{Axis({0,1,2,3}),Axis({0,1,2,3,4})};
    const Mixed bc{Dirichlet{30},NormalGradient{},NormalGradient{},NormalGradient{}};
    const auto start=initial(g);
    MaterialMap map(20,{1,1,0});
    const double limit=material_dt_limit(g,map,bc);
    Run test(start);
    auto unchanged=[&] {
        test.gather();
        if (!rank) {
            CHECK(std::equal(start.current(),start.current()+20,test.result.current()));
            CHECK(std::equal(start.next(),start.next()+20,test.result.next()));
        }
    };
    auto reject=[&](int n, double dt, const RectilinearGrid& grid, const MaterialMap& m, const Mixed& walls) {
        must_throw<std::invalid_argument>([&] { test.solve(n,dt,grid,m,walls); });
        unchanged();
    };
    const double inf=std::numeric_limits<double>::infinity();
    reject(1,limit,g,{},bc);
    reject(-1,limit,g,map,bc);
    for (double dt : {0.,-limit,inf,std::nextafter(limit,inf)}) reject(1,dt,g,map,bc);
    for (Material bad : {Material{0,1,0},{1,-1,0},{1,1,NAN},{inf,1,0},{1,inf,0},
                         {1,std::numeric_limits<double>::denorm_min(),0}}) {
        auto copy=map;
        copy.back()=bad; // last rank only, including a valid map with unrepresentable weights
        reject(0,limit,g,copy,bc);
    }
    auto walls=bc;
    walls.top=Dirichlet{3};
    reject(1,limit,g,map,walls);
    walls.top=Convection{-1,3};
    reject(1,limit,g,map,walls);
    auto incorrect=g;
    incorrect.x=Axis::stretched(4,3,0);
    reject(1,limit,incorrect,map,bc);
#ifdef HEAT2D_MATERIAL_MPI
    must_throw<std::invalid_argument>([&] { test.slab.advance_material(1,limit,g,nullptr,bc,nullptr,policy); });
    unchanged();
    auto reject_policy=[&](MaterialPolicy choice) {
        must_throw<std::invalid_argument>([&] {
            test.slab.advance_material(9,limit,g,rank ? nullptr : &map,bc,nullptr,choice);
        });
        unchanged();
    };
    reject_policy(static_cast<MaterialPolicy>(42));
    // A finite source at a free interior node whose scaled weight underflows.
    auto tiny=map;
    tiny[13].source=std::numeric_limits<double>::denorm_min();
    reject(9,limit,g,tiny,bc);
    if (workers>1) {
        reject_policy(rank ? MaterialPolicy::base : MaterialPolicy::batch);
        reject_policy(rank ? MaterialPolicy::wall : static_cast<MaterialPolicy>(42));
        reject(rank ? 0 : 1,limit,g,map,bc);
        reject(1,rank ? limit/2 : limit,g,map,bc);
        walls=bc;
        if (rank==1) walls.top=NormalGradient{.25};
        reject(1,limit,g,map,walls);
        incorrect=g;
        if (rank==workers-1) incorrect.y=Axis({0,1,2,3.01,4});
        reject(1,limit/2,incorrect,map,bc);
    }
#endif
    // Change only the last row on the second call. A previously exchanged
    // conductivity must not leak into the new set of face weights.
    auto ref=start;
    test.compare(report,ref,3,.05,g,map,bc);
    auto changed=map;
    for (int i=16; i<20; ++i) changed[i]={3,2,4};
    test.compare(report,ref,4,.05,g,changed,bc);

    // Extreme opposite values trigger the wide intermediate path, yet
    // the result is bounded. Place the jump on every partition boundary.
    const double max=std::numeric_limits<double>::max();
    Field wide(4,5);
    for (int j=0; j<5; ++j)
        std::fill_n(wide.exchange_data()+4*j,4,j%2 ? max : -max);
    Run extreme(wide);
    extreme.compare(report,wide,2,.125,g,map,{});

    // Only the last row overflows. Starting at 13/16 of max gives
    // one accepted step (15/16 at the top), then a failed second step.
    for (int completed : {0,1}) {
        Field hot(4,5);
        for (int i=16; i<20; ++i) map[i].source=max;
        std::fill_n(hot.exchange_data(),20,completed ? .8125*max : max);
        Run failing(hot);
        advance_material(hot,completed,.125,g,map,{});
        must_throw<std::overflow_error>([&] { failing.solve(3,.125,g,map,{}); });
        failing.gather();
        if (!rank) CHECK(std::equal(hot.current(),hot.current()+20,failing.result.current()));
    }
}

#ifdef HEAT2D_MATERIAL_MPI
// An operator owns the accepted coefficients. Copies denote the same
// collective construction, even after the source slab and inputs are gone.
void operator_checks()
{
    static_assert(std::is_copy_constructible_v<MaterialOperator>);
    static_assert(!std::is_copy_assignable_v<MaterialOperator>);
    constexpr int cols=7, rows=5;
    constexpr double dt=1./64;
    const RectilinearGrid g{Axis({0,1,2,3,4,5,6}),Axis({0,1,2,3,4})};
    const Mixed bc{NormalGradient{1},Convection{3,5},Dirichlet{23},Convection{2,9}};
    const MaterialMap map(cols*rows,{1,2,-1});
    Field ref=initial(g);
    Run test(ref);
    Differences d;
    auto unchanged=[&] {
        test.gather();
        if (!rank) d.compare(ref,test.result);
    };
    const auto original=[&] {
        Run source(ref);
        auto grid=g;
        auto walls=bc;
        auto input=map;
        auto op=source.slab.prepare_material(dt,grid,rank ? nullptr : &input,walls);
        input[cols+1]={4,3,12};
        grid.x=Axis({0,1,2,3.25,4,5,6});
        walls.bottom=Dirichlet{0};
        return op;
    }();
    const auto copy=original;
    auto changed=map;
    changed[(rows-1)*cols+3]={4,3,23};
    const auto other=test.slab.prepare_material(dt,g,rank ? nullptr : &changed,bc);
    const auto equivalent=test.slab.prepare_material(dt,g,rank ? nullptr : &map,bc);
    unchanged(); // Assembly must not project any field.
    auto apply=[&](int steps, const MaterialOperator& op, const MaterialMap& input) {
        distributed::MaterialDiagnostics diag{};
        test.slab.advance_material(steps,op,nullptr,nullptr,&diag);
        CHECK(diag.reused && diag.compare==0);
        if (!rank) advance_material(ref,steps,dt,g,input,bc);
        unchanged();
    };
    apply(0,rank ? copy : original,map);
    apply(3,original,map);
    apply(2,other,changed);
    apply(1,copy,map);

    auto bad=changed;
    bad.back().capacity=0;
    must_throw<std::invalid_argument>([&] {
        (void)test.slab.prepare_material(dt,g,rank ? nullptr : &bad,bc);
    });
    must_throw<std::invalid_argument>([&] {
        (void)test.slab.prepare_material(dt,g,nullptr,bc);
    });
    if (workers>1) {
        must_throw<std::invalid_argument>([&] { test.slab.advance_material(rank ? 1 : 0,original); });
        must_throw<std::invalid_argument>([&] {
            if (rank) test.slab.advance_material(1,original);
            else test.slab.advance_material(1,dt,g,&map,bc);
        });
        for (const auto* wrong : {&other,&equivalent})
            must_throw<std::invalid_argument>([&] {
                test.slab.advance_material(1,rank ? *wrong : original);
            });
    }
    unchanged();
    apply(2,original,map);
    Field transposed(rows,cols);
    Run incompatible(transposed);
    must_throw<std::invalid_argument>([&] {
        incompatible.slab.advance_material(1,original);
    });
    incompatible.gather();
    if (!rank) d.compare(transposed,incompatible.result);

    // Re-scatter an unprojected field, then recover from overflow using
    // the exact same operator and a fresh field.
    ref=initial(g);
    test.slab.scatter(rank ? nullptr : &ref);
    apply(1,equivalent,map);
    const double max=std::numeric_limits<double>::max();
    auto hot=map;
    hot[3].source=max;
    const auto extreme=test.slab.prepare_material(dt,g,rank ? nullptr : &hot,{});
    std::fill_n(ref.exchange_data(),cols*rows,max);
    test.slab.scatter(rank ? nullptr : &ref);
    must_throw<std::overflow_error>([&] { test.slab.advance_material(1,extreme); });
    test.gather();
    if (!rank) CHECK(std::equal(ref.current(),ref.current()+cols*rows,test.result.current()));
    ref=initial(g);
    test.slab.scatter(rank ? nullptr : &ref);
    test.slab.advance_material(2,extreme);
    if (!rank) advance_material(ref,2,dt,g,hot,{});
    unchanged();
    if (!rank) {
        CHECK(d.pairs==10);
        std::cerr << "operator workers=" << workers << " pairs=" << d.pairs
                  << " max_current=" << d.current << " max_previous=" << d.previous << '\n';
    }
}

// A cache hit is a semantic claim about this exact discrete operator.
// Check that claim on every rank, and both time layers on rank zero.
void assembly_checks()
{
    const bool caching=policy==MaterialPolicy::reuse || policy==MaterialPolicy::wall_reuse;
    const int cols=7, rows=5;
    RectilinearGrid g{Axis({0,1,2,3,4,5,6}),Axis({0,1,2,3,4})};
    MaterialMap map(cols*rows,{1,2,-1});
    Mixed bc{NormalGradient{-1},Convection{1,5},NormalGradient{3},Convection{2,4}};
    double dt=1./64;
    Field ref=initial(g);
    Run test(ref);
    Differences differences;
    MaterialPolicy selected=policy;
    auto advance=[&](const MaterialMap& input, int count, bool same) {
        distributed::MaterialDiagnostics diag{};
        NonuniformProfile profile;
        test.slab.advance_material(count,dt,g,rank ? nullptr : &input,bc,&profile,selected,nullptr,&diag);
        CHECK(diag.reused==(caching && same));
        CHECK(std::isfinite(diag.boundary) && diag.boundary>=0);
        CHECK(std::isfinite(diag.cpu) && diag.cpu>=0);
        test.gather();
        if (!rank) {
            advance_material(ref,count,dt,g,input,bc);
            differences.compare(ref,test.result);
        }
    };
    advance(map,1,false);
    advance(MaterialMap(map),2,true); // Equal values in a different allocation.
    auto& edge=map[(rows-1)*cols+2];
    edge.conductivity=4;
    advance(map,2,false);
    edge.capacity=3;
    advance(map,1,false);
    edge.source=9;
    advance(map,1,false);
    g.x=Axis({0,1,2,3.25,4,5,6});
    advance(map,2,false);
    g.y=Axis({0,1,2,3.25,4});
    advance(map,2,false);
    dt/=2;
    advance(map,1,false);
    bc.bottom=NormalGradient{-2};
    advance(map,1,false);
    bc.top=Convection{4,4};
    advance(map,1,false);
    bc.top=Convection{4,6};
    advance(map,2,false);
    bc.bottom=Dirichlet{32};
    advance(map,0,false);
    bc.bottom=Dirichlet{31};
    advance(map,3,false);
    if (caching) {
        selected=policy==MaterialPolicy::reuse ? MaterialPolicy::wall_reuse : MaterialPolicy::reuse;
        advance(map,1,false);
        advance(map,1,true);
        selected=policy;
        advance(map,1,false);
    }

    if (caching && workers>1) {
        // A would-be hit on rank zero must still validate every other rank.
        auto other=g;
        if (rank==workers-1) other.x=Axis({0,1,2,3,4,5,6});
        must_throw<std::invalid_argument>([&] {
            test.slab.advance_material(1,dt,other,rank ? nullptr : &map,bc,nullptr,policy);
        });
    }
    // A rejected replacement must not project a changed wall, corrupt a
    // buffer, or evict the last successfully assembled operator.
    auto invalid=map;
    invalid.back().capacity=0;
    auto changed=bc;
    changed.bottom=Dirichlet{0};
    must_throw<std::invalid_argument>([&] {
        test.slab.advance_material(1,dt,g,rank ? nullptr : &invalid,changed,nullptr,policy);
    });
    test.gather();
    if (!rank) differences.compare(ref,test.result);
    advance(map,1,true);
    ref=initial(g);
    test.slab.scatter(rank ? nullptr : &ref);
    advance(map,2,true); // New temperatures must still receive Dirichlet projection.

    // Horizontal walls: failure on a cache hit, then restart using exactly
    // the same assembled coefficients. Scratch contents can be unspecified.
    const double max=std::numeric_limits<double>::max();
    bc={};
    map[3].source=max;
    advance(map,1,false);
    std::fill_n(ref.exchange_data(),cols*rows,max);
    test.slab.scatter(rank ? nullptr : &ref);
    must_throw<std::overflow_error>([&] {
        test.slab.advance_material(1,dt,g,rank ? nullptr : &map,bc,nullptr,policy);
    });
    test.gather();
    if (!rank) CHECK(std::equal(ref.current(),ref.current()+cols*rows,test.result.current()));
    ref=initial(g);
    test.slab.scatter(rank ? nullptr : &ref);
    advance(map,2,true);

    // Zero h skips the overflowing ambient difference. Positive h requires
    // the wide fallback. The other end switches between N and D.
    map[3].source=1;
    std::fill_n(ref.exchange_data(),cols*rows,-max);
    test.slab.scatter(rank ? nullptr : &ref);
    bc.bottom=Convection{0,max};
    bc.top=NormalGradient{1};
    advance(map,1,false);
    bc.bottom=Convection{1,max};
    bc.top=Dirichlet{max};
    advance(map,1,false);
    advance(map,2,true);
    if (!rank) CHECK(differences.pairs==(caching ? 24 : 21));
}

// All ranks advance nonconstant temperatures. One hot interior cell crosses
// the representable range half a time step after the requested good prefix.
// Weak diffusion keeps that crossing well away from rounding ambiguity.
void recovery()
{
    const RectilinearGrid g{Axis({0,1,2,3}),Axis({0,1,2,3,4})};
    constexpr double dt=1./32;
    const double max=std::numeric_limits<double>::max();
    MaterialMap map(20,{1e-16,1,max/8});
    map[13].source=max;
    Differences restart;
    // First and last step in an eight-step block, then inside odd/even
    // tail blocks after an accepted block, including a one-step tail.
    for (const auto& [accepted,requested] : std::array<std::pair<int,int>,6>{{
            {0,8},{7,8},{8,9},{9,11},{10,12},{15,16}}}) {
        Field ref(4,5);
        ref.exchange_data()[13]=(1-(accepted+.5)*dt)*max;
        Run failing(ref);
        advance_material(ref,accepted,dt,g,map,{});
        auto trial=ref;
        must_throw<std::overflow_error>([&] { advance_material(trial,1,dt,g,map,{}); });
        must_throw<std::overflow_error>([&] { failing.solve(requested,dt,g,map,{}); });
        failing.gather();
        if (!rank) CHECK(std::equal(ref.current(),ref.current()+20,failing.result.current()));
        // A new call must refresh halos after restoration and produce two
        // accepted buffers, regardless of parity at the failed step.
        failing.compare(restart,ref,2,dt,g,MaterialMap(20,{1,1,0}),{});
    }
    if (!rank) CHECK(restart.pairs==6);
}
#endif

// Outside the timed runs, recover both layers at every step for a separate
// heat audit. The 48-step call also checks equivalence with a single setup.
void scale()
{
    CHECK(workers==4);
    if (!rank)
        std::cout << std::setprecision(17)
                  << "backend,n,layout,steps,dt,max_current,max_previous,max_node,max_region,max_slab,"
                     "max_step,max_cumulative,abs_interface,abs_cut,abs_overlap\n";
    const Mixed bc{Dirichlet{25},Convection{3,15},NormalGradient{.25},Convection{2,10}};
    for (int n : {64,256,1024}) {
        const RectilinearGrid g{Axis::stretched(n-1,1,.6),Axis::stretched(n-1,1,-.4)};
        for (bool horizontal : {true,false}) {
            Field ref(n,n);
            MaterialMap map;
            double dt=0;
            if (!rank) {
                map.reserve(n*n);
                for (int j=0; j<n; ++j)
                    for (int i=0; i<n; ++i) {
                        map.push_back((horizontal ? j : i)>=n/2 ? Material{8,3,-5} : Material{1,2,12});
                        ref.exchange_data()[j*n+i]=20+30*g.x.node(i)*(1-g.y.node(j));
                    }
                dt=.8*material_dt_limit(g,map,bc);
            }
#ifdef HEAT2D_MATERIAL_MPI
            MPI_Bcast(&dt,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
#endif
            Run single(ref), batch(ref);
            material_audit::Balance q(n,workers);
            Differences d;
            int stride=1;
#ifdef HEAT2D_MATERIAL_MPI
            single.freeze(dt,g,map,bc);
            if (deferred()) stride=2;
#endif
            if (stride==2) {
                // Two accepted buffers per call exercise deferred reduction.
                // For t=0 use the projected state in the first heat budget.
                if (!rank) advance_material(ref,0,dt,g,map,bc);
                Field middle(n,n);
                for (int t=0; t<48; t+=2) {
                    if (!rank) std::copy_n(t ? single.result.current() : ref.current(),n*n,middle.next());
                    single.compare(d,ref,2,dt,g,map,bc);
                    if (!rank) {
                        std::copy_n(single.result.next(),n*n,middle.exchange_data());
                        q.observe(middle,g,map,bc,dt);
                        q.observe(single.result,g,map,bc,dt);
                    }
                }
            } else {
                for (int t=0; t<48; ++t) {
                    single.compare(d,ref,1,dt,g,map,bc);
                    if (!rank) q.observe(single.result,g,map,bc,dt);
                }
            }
            batch.solve(48,dt,g,map,bc);
            batch.gather();
            if (!rank) {
                d.compare(ref,batch.result);
                CHECK(d.pairs==48/stride+1 && q.interface_heat>0 && q.cut_heat>0);
                CHECK(horizontal ? q.overlap_heat>0 : q.overlap_heat==0);
                CHECK(q.node<1e-12L && q.slab<1e-12L && q.region<1e-12L);
                CHECK(q.step<1e-12L && q.cumulative<1e-11L);
                std::cout << backend << ',' << n << ',' << (horizontal ? "aligned" : "crossing")
                          << ",48," << dt << ',' << d.current << ',' << d.previous << ',' << q.node
                          << ',' << q.region << ',' << q.slab << ',' << q.step << ',' << q.cumulative
                          << ',' << q.interface_heat << ',' << q.cut_heat << ',' << q.overlap_heat
                          << std::endl;
            }
        }
    }
}

void check(int argc, char** argv)
{
    bool scaled=false;
#ifdef HEAT2D_MATERIAL_MPI
    bool selected=false;
#endif
    for (int i=1; i<argc; ++i) {
        const std::string_view arg=argv[i];
        if (arg=="--scale" && !scaled) {
            scaled=true;
            continue;
        }
#ifdef HEAT2D_MATERIAL_MPI
        if (arg=="--policy" && !selected && i+1<argc) {
            selected=true;
            const std::string_view name=argv[++i];
            if (name=="base") policy=MaterialPolicy::base;
            else if (name=="batch") policy=MaterialPolicy::batch;
            else if (name=="compact") policy=MaterialPolicy::compact;
            else if (name=="both") policy=MaterialPolicy::both;
            else if (name=="wall") policy=MaterialPolicy::wall;
            else if (name=="reuse") policy=MaterialPolicy::reuse;
            else if (name=="wall-reuse") policy=MaterialPolicy::wall_reuse;
            else if (name=="operator") use_operator=true;
            else throw std::invalid_argument("unknown material policy");
            continue;
        }
#endif
        throw std::invalid_argument("unexpected test option");
    }
    if (scaled) return scale();
#ifdef HEAT2D_MATERIAL_MPI
    recovery();
    if (use_operator) operator_checks();
    if (policy==MaterialPolicy::wall || policy==MaterialPolicy::reuse || policy==MaterialPolicy::wall_reuse)
        assembly_checks();
#endif
    CHECK(workers>0);
    Differences report;
    guards(report);
    all_walls(report,std::max(3,workers));
    all_walls(report,11);
    steady(report);
    if (!rank)
        std::cout << std::setprecision(17)
                  << "backend,workers,case,cols,rows,parts,steps,dt,max_current,max_previous,max_node,"
                     "max_region,max_slab,max_step,max_cumulative,abs_interface,abs_cut,abs_overlap,"
                     "source_heat,external_heat,abs_thermostat\n";
    const Mixed mixed{Dirichlet{40},Convection{2,0},NormalGradient{4},Convection{2,10}};
    heat(report,"aligned",mixed);
    heat(report,"shifted",mixed);
    heat(report,"crossing",{});
    heat(report,"enclosed",{NormalGradient{-2},Convection{5,0},Convection{2,10},NormalGradient{3}});
    heat(report,"stairs",{Dirichlet{30},NormalGradient{-1},Dirichlet{30},Convection{25,5}});
    heat(report,"single",mixed);
    if (!rank) {
        CHECK(report.pairs==1426);
        std::cerr << backend << " workers=" << workers << " pairs=" << report.pairs
                  << " max_current=" << report.current << " max_previous=" << report.previous << '\n';
    }
}
} // namespace

int main(int argc, char** argv)
{
#ifdef HEAT2D_MATERIAL_MPI
    MPI_Init(nullptr,nullptr);
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&workers);
    try {
        check(argc,argv);
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
#else
    omp_set_dynamic(0);
    workers=omp_get_max_threads();
    check(argc,argv);
#endif
}
