// Independent heat audit on the exact meshes, initial fields and wall
// parameters of the confirmation. Full gathers are outside the benchmark.
#include "mixed_heat.hpp"
#include "../src/mpi_thread.hpp"
#include "../tools/mixed_cases.hpp"
#include "heat2d/mixed_hybrid.hpp"
#include <algorithm>
#include <iostream>
#include <optional>
#ifdef __linux__
#include "../tools/mixed_placement.hpp"
#endif

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

void audit(int rank, int n, std::string_view label, int count, MixedExchange mode,
           bool compact)
{
    const int interval=n==256 ? 16 : 1;
    const double h=1.0/n, dt=h*h/8;
    const mixed_test::Plate plate{h,h,1,1};
    const auto bc=bench::walls(label);
    MixedSlab slab(n+1,n+1);
    std::optional<Field> expected, actual;
    long double initial=0, outward=0, worst=0, drift=0;
    double difference=0;
    if (!rank) {
        expected.emplace(bench::initial(n));
        actual.emplace(n+1,n+1);
        initial=mixed_test::energy(*expected,plate);
    }
    slab.scatter(rank ? nullptr : &*expected);
    // A one-step audit resets the synchronization state every time. Also
    // recompute every prefix in a single uninstrumented parallel region,
    // keeping both buffers, so the two-party gate must be reusable.
    const bool prefixes=direct_protocol(mode) && !compact && n==256 && label=="DRNR";
    std::optional<MixedSlab> batch;
    std::optional<Field> seed, prefix;
    if (prefixes) {
        batch.emplace(n+1,n+1);
        if (!rank) {
            seed=*expected;
            prefix.emplace(n+1,n+1);
        }
    }
    MixedProfile profile;
    profile.trace_steps=direct_protocol(mode);
    for (int j=0; j<count; ++j) {
        advance_mixed_hybrid(slab,1,1,1,dt,h,h,bc,2,&profile,mode,interval,compact);
        CHECK(profile.timeline.size()==(direct_protocol(mode) ? 2u : 0u));
        CHECK(profile.workers.size()==2);
        const auto& main=profile.workers[0];
        const auto& other=profile.workers[1];
        CHECK(other.test_calls==0 && other.test_sweeps==0 && other.test_done==0);
        // N is divisible by eight. Rank 0 gets the extra physical row;
        // the other primary threads defer their first row until Waitall.
        const int moved=fixed_split(mode) ? split_rows(mode,rank==1 || rank==2,rank==3) :
            mode==MixedExchange::direct_balance && mixed_wide_available() ? 8 :
            mode==MixedExchange::shift ? 4 : 0;
        const int independent=n/8+(rank==0 ? 1 : -1)-moved;
        if (separates_waits(mode)) {
            const bool primary=primary_edges(mode);
            CHECK(main.independent_rows==independent);
            CHECK(other.independent_rows==n/8-(rank<3)+moved);
            CHECK(main.edge_rows==(rank>0)+(primary && rank<3));
            CHECK(other.edge_rows==(!primary && rank<3));
            CHECK(std::abs(main.wait_s-(main.recv_wait_s+main.send_wait_s))<1e-12);
            CHECK(other.recv_wait_s==0 && other.send_wait_s==0);
            if (primary) CHECK(main.halo_wait_s==0 && other.halo_wait_s==0);
        }
        const std::uint64_t checks=(independent-1)/interval;
        const std::uint64_t neighbors=(rank>0)+(rank<3);
        const auto requests=neighbors*(polls_receives(mode) ? 1 : 2);
        CHECK(main.test_sweeps>0 && main.test_sweeps<=checks);
        CHECK(main.test_done<=requests);
        if (mode==MixedExchange::limited || fixed_split(mode)) CHECK(main.test_sweeps==1);
        if (fixed_split(mode)) CHECK(main.test_calls==neighbors);
        if (mode==MixedExchange::some) {
            CHECK(main.test_calls==main.test_sweeps);
        } else {
            CHECK(main.test_calls>=requests+main.test_sweeps-1);
            CHECK(main.test_calls<=requests*main.test_sweeps);
        }
        slab.gather(rank ? nullptr : &*actual);
        if (prefixes) {
            batch->scatter(rank ? nullptr : &*seed);
            advance_mixed_hybrid(*batch,j+1,1,1,dt,h,h,bc,2,nullptr,mode,interval);
            batch->gather(rank ? nullptr : &*prefix);
        }
        if (rank) continue;
        advance_mixed(*expected,1,1,1,dt,h,h,bc);
        if (prefixes) {
            difference=std::max(difference,max_difference(*expected,*prefix));
            expected->swap_buffers();
            prefix->swap_buffers();
            difference=std::max(difference,max_difference(*expected,*prefix));
            expected->swap_buffers();
            prefix->swap_buffers();
        }
        const long double after=mixed_test::energy(*actual,plate);
        difference=std::max(difference,max_difference(*expected,*actual));
        expected->swap_buffers();
        actual->swap_buffers();
        difference=std::max(difference,max_difference(*expected,*actual));
        CHECK(difference<=1e-12);
        const long double before=mixed_test::energy(*actual,plate);
        const long double transfer=dt*mixed_test::power(*actual,bc,plate).total();
        expected->swap_buffers();
        actual->swap_buffers();
        outward+=transfer;
        const auto residual=std::abs(after-before+transfer);
        const auto cumulative=std::abs(after-initial+outward);
        CHECK(residual<1e-12L && cumulative<1e-11L);
        worst=std::max(worst,residual);
        drift=std::max(drift,cumulative);
    }
    if (!rank) {
        std::cout << n << ',' << label << ',' << interval << ',' << count << ','
                  << difference << ',' << worst << ',' << drift << '\n';
    }
}
} // namespace

int main(int argc, char** argv)
{
    if (!init_funneled(&argc,&argv)) return 1;
    int rank=0, size=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&size);
    try {
        CHECK(size==4);
#ifdef __linux__
        // Optional: STEPS MODE --cpus R0T0 R0T1 ... R3T1.
        const bool pinned=argc==4+bench::cores && std::string_view(argv[3])=="--cpus";
        CHECK(argc==2 || argc==3 || pinned);
        bench::Team team{rank,size,2,{}};
        if (pinned) {
            bench::parse_cpus(team,argv+4);
            bench::placement(team,true);
        }
#else
        CHECK(argc==2 || argc==3);
#endif
        const std::string_view name=argc>=3 ? argv[2] : "poll";
        const bool compact=name=="direct-compact";
        const auto mode=compact ? MixedExchange::direct : parse_mixed_exchange(name);
        CHECK(uses_polling(mode));
        const int count=parse<int>(argv[1]);
        CHECK(count>0 && count<=96);
        if (!rank) std::cout << std::setprecision(17)
            << "N,layout,interval,steps,max_abs_diff,max_step_error,max_cumulative_error\n";
        for (int n : {256,1024})
            for (auto wall : {"DRNR","RNDR"}) {
                audit(rank,n,wall,count,mode,compact);
#ifdef __linux__
                if (pinned) bench::placement(team,false);
#endif
            }
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
