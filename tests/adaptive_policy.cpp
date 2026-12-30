#include "../src/mpi_hybrid.hpp"
#include <iostream>
#include <limits>

int main()
{
    using namespace heat2d::distributed;
    using namespace adaptive;
    const auto require = [](bool ok) {
        if (!ok) throw std::runtime_error("adaptive policy check failed");
    };
    require(parse_schedule("adaptive-v3.1")==Schedule::adaptive_v31);
    require(parse_schedule("adaptive-v3.2")==Schedule::blend);
    require(parse_schedule("adaptive-v3.3")==Schedule::front4);
    require(parse_schedule("adaptive-once")==Schedule::feedback);
    require(parse_schedule("adaptive-block8")==Schedule::steady8);
    require(parse_schedule("adaptive")==Schedule::periodic);
    require(Block8Timing{}.steps()==Block8Timing("8,24").steps());
    require(Block8Timing("176").steps()==std::array<int,3>{176,0,0});
    require(Block8Timing("8,16,72").steps()==std::array<int,3>{8,16,72});
    for (const char* spec : {"", "0", "12", "-8", "8,8", "24,16", "8,16,24,32",
                             "184", "8,", ",8", "8,,16", "8,16x", "999999999999"}) {
        bool rejected = false;
        try {
            (void)Block8Timing(spec);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        require(rejected);
    }
    require(feedback_shift(512,0,2,1,0,true,true)==32);
    require(feedback_shift(512,31,2,1,0,true,true)==31);
    require(feedback_shift(512,32,2,1,0,true,true)==64);
    require(feedback_shift(512,64,1,3,0,true,true)==-64);
    require(feedback_shift(512,8,1,2,0,true)==-64);
    require(feedback_shift(512,8,1,2,0,false)==0);
    require(feedback_shift(512,8,2,1,0,true)==32);
    require(feedback_shift(512,0,1,1,1,true)==11);
    require(feedback_shift(512,0,1,1,0.01,true)==0);
    require(feedback_shift(127,2,1,2,0,true)==2);
    require(feedback_shift(512,8,1,0,1,true)==8);
    require(feedback_shift(512,8,1,2,std::numeric_limits<double>::infinity(),true)==8);
    for (int n=128; n<1024; ++n) {
        const int q=(n+1)/2;
        for (int current : {-q/4, 0, q/8})
            for (double slow : {0.1, 0.5, 1.0, 1.25, 2.0}) {
                const int d=feedback_shift(n,current,1,slow,0.05,true);
                require(d>=-q/4 && d<=q/8);
                const auto a=hybrid_detail::slots(n,2,0,false,d);
                const auto b=hybrid_detail::slots(n,2,1,false,d);
                require(a.first==0 && b.end==n && a.end==b.first);
                require(a.end>=8 && n-b.first>=7);
            }
    }
    require(tile_depth(4,19,2)==2 && tile_depth(4,20,2)==4);
    require(tile_depth(8,37,2)==4 && tile_depth(8,38,2)==8);
    require(tile_depth(2,1024,2)==2 && tile_depth(4,1024,2)==4);
    require(local_shift(0,256,true)==8 && local_shift(32,256,true)==24);
    require(local_shift(33,256,false)==32 && local_shift(9,32,true)==3);
    require(viable(2, 4, 16) && !viable(1, 4, 16) && !viable(2, 1, 16) && !viable(2, 4, 15));
    require(min_steps == 64 && max_prefix == 12);
    require(budget_steps(true) == 120 && budget_steps(false) == 192);
    require(epoch(631, 120)==631 && epoch(632, 120)==512);
    require(epoch(703, 192)==703 && epoch(704, 192)==512);
    require(epoch(std::numeric_limits<int>::max(), 192)==512);
    require(!try_reverse(1024, std::numeric_limits<int>::max(), 2));
    require(epoch(575)==575 && epoch(576)==512);
    require(!try_reverse(1024,128,2) && try_reverse(1024,129,2));
    require(try_reverse(1024,512,2) && !try_reverse(1024,513,2));
    require(!local_probe(64,1024,512,2) && !local_probe(63,1024,513,2));
    require(local_probe(64,1024,513,2) && local_probe(191,1024,513,2));
    require(!local_probe(192,1024,513,2));
    require(choose({100, 97, 0, 0})==0 && choose({100, 96, 98, 0})==1);
    require(choose({100, 95, 90, 90})==2 && choose({100, 95, 0, 85})==3);
    require(choose({100, 98, 0, 0, 90})==4);
    require(switch_wins({100, 94, 91, 100}));
    require(!switch_wins({100, 95, 90, 100}));
    require(!switch_wins({100, 50, 101, 100}));
    require(!switch_wins({100, 0, 90, 100}));
    require(!switch_wins({100, 90, 90, std::numeric_limits<double>::infinity()}));
    require(transfer(256, 2, 4, 128, 128)==0);
    require(transfer(256, 2, 20, 128, 128)==10);
    require(transfer(256, 4, 20, 64, 64)==15);
    require(transfer(256, 2, 1000, 128, 128)==32);
    require(transfer(256, 2, 20, 128, 180)==0);
    require(transfer(256, 2, std::numeric_limits<double>::infinity(), 1, 1)==0);
    for (int team = 2; team <= 16; ++team)
        for (int n = 4*team; n <= 257; ++n) {
            const int q = (n+team-1)/team;
            for (int d = 0; d <= q/4; ++d) {
                int prev = 0;
                for (int t = 0; t < team; ++t) {
                    const auto s = hybrid_detail::slots(n, team, t, false, d);
                    require(s.first == prev && s.end > s.first);
                    if (!t) require(s.end == q-d && s.end >= 2);
                    if (d <= q/8) {
                        const int depth = tile_depth(8, n, team);
                        if (depth > 2)
                            require(s.end-s.first >= (t ? 2*depth-1 : 2*depth));
                    }
                    prev = s.end;
                }
                require(prev == n);
            }
        }
    std::cout << "adaptive thresholds, cost model, safeguards and row coverage passed\n";
}
