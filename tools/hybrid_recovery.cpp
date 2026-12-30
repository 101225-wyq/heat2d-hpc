// End-to-end placement experiment for short, independent solves on one host.
#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "placement.hpp"
#include <iomanip>
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;
constexpr int count = 6, cutoff = count-2;

// F has no online reduction. M observes natural recovery, S rebinds in place.
// Uppercase B/E require one slow solve, lowercase b/e two consecutive ones.
struct Monitor {
    char policy;
    double limit;
    int hit = 0;
    bool previous = false;
    bool watching(int step) const { return policy!='F' && !hit && step<=cutoff; }
    void sample(int step, double elapsed) {
        const bool slow = elapsed>limit;
        if (slow && (previous || (policy!='b' && policy!='e')))
            hit = step;
        previous = slow;
    }
    bool rebind() const { return hit && policy!='M'; }
    char target() const {
        if (policy=='B' || policy=='b') return 'B';
        if (policy=='E' || policy=='e') return 'E';
        return 'A';
    }
};

void run(World w, int nx, int ny, int steps, int team, int threshold, std::string_view order,
         bool explicit_groups)
{
    // In explicit mode every letter is a recorded, fixed-placement group.
    // P primes a shared job, D is direct, W heats up and T is its target.
    if (explicit_groups) {
        std::size_t i = !order.empty() && order.front()=='P' ? 1 : 0;
        if (i==order.size()) throw std::invalid_argument("missing measured group");
        while (i<order.size()) {
            if (order[i]=='D') ++i;
            else if (order.substr(i,2)=="WT") i+=2;
            else throw std::invalid_argument("expected optional P then D or WT groups");
        }
    }
    check_size(nx,ny);
    if (w.size!=4 || team!=2 || steps!=96 || ny/4<128 ||
        !adaptive::local_probe(steps,nx+2,(ny+3)/4,team) ||
        threshold<0 || threshold>60000 || order.empty() || order.size()>32 ||
        (!explicit_groups && order.find_first_not_of("FMSBEbe")!=std::string_view::npos))
        throw std::invalid_argument("expected large 4x2, 96 steps, 0..60000 ms, 1..32 policies FMSBEbe");
    MPI_Comm peers;
    MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,&peers);
    int size = 0;
    MPI_Comm_size(peers,&size);
    MPI_Comm_free(&peers);
    if (size!=w.size) throw std::runtime_error("single host required");

    const Partition part(w,nx+2,ny);
    const auto rate = experiment_rate(nx,ny);
    std::optional<Field> ref,result;
    if (!w.rank) {
        ref = experiment_field(nx,ny);
        result.emplace(nx+2,ny+2);
        std::cout << std::setprecision(17);
    }
    Field initial(nx+2,part.owned+2);
    scatter(w,part,ref ? &*ref : nullptr,initial);
    if (!w.rank) advance(*ref,rate,steps);
    // Retain all six results for out-of-band two-layer checks.
    std::vector<Field> fields(count,initial);
    const TeamCounters owners(team,false);
    const auto base = placement(w,owners);
    const Hybrid plan{team,Schedule::steady8};
    using Timings = std::array<double,5+count>;
    double warm_start = 0;
    for (int g=explicit_groups ? 1 : 0; g<=static_cast<int>(order.size()); ++g) {
        const char code = g ? order[g-1] : 'F';
        Monitor control{explicit_groups ? 'F' : code,threshold/1000.};
        for (auto& f : fields) f=initial;
        if (placement(w,owners)!=base) throw std::runtime_error("wrong start map");
        auto active = base;
        Timings local{};
        double hit_end = 0;
        MPI_Barrier(MPI_COMM_WORLD);
        const double start=MPI_Wtime();
        if (explicit_groups && code=='W') warm_start=start;
        for (int i=1; i<=count; ++i) {
            if (i>1) MPI_Barrier(MPI_COMM_WORLD);
            const double before=MPI_Wtime();
            advance_partition(fields[i-1],part,rate,steps,plan);
            const double end=MPI_Wtime();
            const double elapsed=end-before;
            local[4+i]=elapsed;
            if (control.watching(i)) {
                double wall=0;
                MPI_Allreduce(&elapsed,&wall,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
                control.sample(i,wall);
                const double decided=MPI_Wtime();
                local[1]+=decided-end;
                if (control.hit) {
                    hit_end=end;
                    if (control.rebind()) {
                        const auto target=mapped(base,control.target());
                        active=placement(w,owners,&target);
                        local[2]=MPI_Wtime()-decided;
                    }
                }
            }
            if (control.hit && i==control.hit+2) local[4]=end-hit_end;
        }
        if (control.rebind()) {
            const double before=MPI_Wtime();
            placement(w,owners,&base);
            local[3]=MPI_Wtime()-before;
        }
        MPI_Barrier(MPI_COMM_WORLD);
        const double finish=MPI_Wtime();
        local[0]=finish-start;
        // Same local clock for the window spanning warmup and target.
        // This includes intervening verification, reset and synchronization.
        const double span=explicit_groups && code=='T' ? finish-warm_start : local[0];
        const auto final = placement(w,owners);
        if (final!=base) throw std::runtime_error("failed to restore map");

        std::array<Timings,4> all{};
        MPI_Gather(local.data(),local.size(),MPI_DOUBLE,all.data(),local.size(),MPI_DOUBLE,0,MPI_COMM_WORLD);
        std::array<double,4> spans{};
        if (explicit_groups)
            MPI_Gather(&span,1,MPI_DOUBLE,spans.data(),1,MPI_DOUBLE,0,MPI_COMM_WORLD);
        if (!w.rank && g) {
            if (explicit_groups) {
                std::cout << "span," << g << ',' << code;
                for (double t : spans) std::cout << ',' << t;
                std::cout << '\n';
            }
            std::cout << "group," << g << ',' << control.policy << ',' << threshold << ',' << control.hit << '\n';
            std::cout << "map," << g;
            for (auto set : {base,active,final})
                for (int c : set) std::cout << ',' << c;
            std::cout << '\n';
            for (int r=0; r<4; ++r) {
                std::cout << "rank," << g << ',' << r;
                for (double t : all[r]) std::cout << ',' << t;
                std::cout << '\n';
            }
        }
        for (int i=0; i<count; ++i) {
            double diffs[2]{};
            for (double& d : diffs) {
                gather(w,part,fields[i],result ? &*result : nullptr);
                if (!w.rank) {
                    d=max_difference(*result,*ref);
                    if (!(d>=0 && d<=1e-12)) throw std::runtime_error("two-layer mismatch");
                    ref->swap_buffers();
                }
                fields[i].swap_buffers();
            }
            if (!w.rank && g)
                std::cout << "check," << g << ',' << i+1 << ',' << diffs[0] << ',' << diffs[1] << '\n';
        }
    }
}
}

int main(int argc,char** argv)
{
    if (!init_funneled(&argc,&argv)) return 1;
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD,&w.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&w.size);
    try {
        const bool explicit_groups=argc==9 && std::string_view(argv[8])=="--explicit-groups";
        if (argc!=8 && !explicit_groups)
            throw std::invalid_argument("NX NY STEPS TEAM BATCH LIMIT_MS ORDER [--explicit-groups]");
        run(w,parse<int>(argv[1]),parse<int>(argv[2]),parse<int>(argv[3]),parse<int>(argv[4]),
            parse<int>(argv[6]),argv[7],explicit_groups);
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
    }
    MPI_Finalize();
}
