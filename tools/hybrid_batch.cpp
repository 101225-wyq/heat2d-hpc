// Single-host batch experiment. All phase boundaries use rank 0's clock.
// The Linux parent reads the same CLOCK_MONOTONIC around the launcher.
#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include "placement.hpp"
#include "batch_initial.hpp"
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;
using Stamp = std::int64_t;
namespace fs = std::filesystem;
constexpr int cases = 6, steps = 96;

Stamp now()
{
    timespec t{};
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0)
        throw std::runtime_error("clock_gettime failed");
    return Stamp{1000000000} * t.tv_sec + t.tv_nsec;
}

// The six independent inputs have distinct source locations and amplitudes.
// The serial reference is independent of the measured initializer.
Field input(int nx, int ny, int id)
{
    auto f = experiment_field(nx,ny);
    f.set_inside(1 + id*nx/7, 1 + (7-id)*ny/7, 2.0 + id);
    return f;
}

fs::path filename(const fs::path& dir, int nx, int ny, int id)
{
    return dir / (std::to_string(nx)+"x"+std::to_string(ny)+"-"+std::to_string(id)+".bin");
}

std::streamsize bytes(const Field& f)
{
    return static_cast<std::streamsize>(f.cols()) * f.rows() * sizeof(double);
}

void references(int nx, int ny, const fs::path& dir)
{
    if (!fs::create_directory(dir))
        throw std::runtime_error("expected new reference directory");
    for (int id=1; id<=cases; ++id) {
        auto ref = input(nx,ny,id);
        advance(ref,experiment_rate(nx,ny),steps);
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(filename(dir,nx,ny,id),std::ios::binary);
        for (int k=0; k<2; ++k) {
            out.write(reinterpret_cast<const char*>(ref.current()),bytes(ref));
            ref.swap_buffers();
        }
        out.close();
    }
}

struct Sample {
    Stamp allocated{}, generated{}, sent{};
    Stamp ready{}, solved{}, gathered{}, checked{};
    std::array<double,2> errors{};
};

void check(Field& result, const fs::path& file, Sample& sample)
{
    std::ifstream in(file,std::ios::binary);
    Field ref(result.cols(),result.rows());
    for (double& error : sample.errors) {
        if (!in.read(reinterpret_cast<char*>(ref.exchange_data()),bytes(ref)))
            throw std::runtime_error("missing or short serial reference");
        error = max_difference(result,ref);
        if (error>1e-12) throw std::runtime_error("two-layer mismatch");
        result.swap_buffers();
    }
    if (in.peek()!=std::char_traits<char>::eof() || in.bad())
        throw std::runtime_error("invalid serial reference");
}

void solve(World w, int nx, int ny, int id, const fs::path& dir, Sample& sample,
           std::string_view mode)
{
    const Partition part(w,nx+2,ny);
    const auto rate = experiment_rate(nx,ny);
    std::optional<Field> initial,result;
    const bool centralized = mode.empty() || mode=="scatter";
    if (!w.rank) {
        if (mode.empty()) initial = input(nx,ny,id);
        else if (centralized) initial.emplace(nx+2,ny+2);
        result.emplace(nx+2,ny+2);
    }
    Field local(nx+2,part.owned+2);
    if (!mode.empty()) {
        sample.allocated = now();
        if (initial) batch::generate(*initial,ny,1,id,false,false);
        if (!centralized) {
            const int first = part.offsets[w.rank]/local.cols();
            batch::generate(local,ny,first,id,true,mode=="factor");
        }
        sample.generated = now();
    }
    if (centralized) scatter(w,part,initial ? &*initial : nullptr,local);
    if (!mode.empty()) sample.sent = centralized ? now() : sample.generated;
    MPI_Barrier(MPI_COMM_WORLD);
    sample.ready = now();
    advance_partition(local,part,rate,steps,Hybrid{2,Schedule::steady8});
    MPI_Barrier(MPI_COMM_WORLD);
    sample.solved = now();
    // Collect both layers before reading the reference. Keep the two
    // Gatherv calls adjacent so that verification never enters this phase.
    for (int k=0; k<2; ++k) {
        gather(w,part,local,result ? &*result : nullptr);
        local.swap_buffers();
        if (result) result->swap_buffers();
    }
    sample.gathered = now();
    if (result) check(*result,filename(dir,nx,ny,id),sample);
}

void run(World w, int nx, int ny, int first, int count, const fs::path& dir,
         Placement& cpus, Stamp& setup, std::array<Sample,cases>& samples,
         std::string_view mode)
{
    if (w.size!=4 || first<1 || first>cases || count<1 || count>cases-first+1)
        throw std::invalid_argument("expected four ranks and a nonempty subrange of cases 1..6");
    MPI_Comm peers;
    MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,&peers);
    int size = 0;
    MPI_Comm_size(peers,&size);
    MPI_Comm_free(&peers);
    if (size!=w.size) throw std::runtime_error("single host required");
    const TeamCounters owners(2,false);
    cpus = placement(w,owners);
    setup = now();
    for (int k=0; k<count; ++k) {
        solve(w,nx,ny,first+k,dir,samples[k],mode);
        // Covers destruction of all per-input buffers and checks thread reuse.
        if (placement(w,owners)!=cpus) throw std::runtime_error("placement changed");
        samples[k].checked = now();
    }
}
}

int main(int argc, char** argv)
{
    const Stamp entry = now();
    int nx=0, ny=0, first=0, count=0;
    std::string_view mode;
    try {
        if (argc<5 || argc>7)
            throw std::invalid_argument("NX NY REFS reference | NX NY REFS FIRST COUNT [scatter|local|factor]");
        nx=parse<int>(argv[1]);
        ny=parse<int>(argv[2]);
        check_size(nx,ny);
        if (ny/4<128 || !adaptive::local_probe(steps,nx+2,(ny+3)/4,2))
            throw std::invalid_argument("expected a large 4x2 block8 problem");
        if (argc==5) {
            if (std::string_view(argv[4])!="reference")
                throw std::invalid_argument("expected reference");
            references(nx,ny,argv[3]);
            return 0;
        }
        first=parse<int>(argv[4]);
        count=parse<int>(argv[5]);
        if (argc==7) {
            mode=argv[6];
            if (mode!="scatter" && mode!="local" && mode!="factor")
                throw std::invalid_argument("expected scatter, local or factor");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    if (!init_funneled(&argc,&argv)) return 1;
    const Stamp initialized = now();
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD,&w.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&w.size);
    Placement cpus{};
    Stamp setup{};
    std::array<Sample,cases> samples{};
    try {
        run(w,nx,ny,first,count,argv[3],cpus,setup,samples,mode);
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    if (MPI_Finalize()!=MPI_SUCCESS) return 1;
    const Stamp finalized=now();
    if (!w.rank) {
        if (!mode.empty()) std::cout << "mode," << mode << '\n';
        std::cout << std::setprecision(17) << "job," << nx << ',' << ny << ',' << steps << ','
                  << first << ',' << count << ',' << entry << ',' << initialized << ','
                  << setup << ',' << finalized;
        for (int c : cpus) std::cout << ',' << c;
        std::cout << '\n';
        for (int i=0; i<count; ++i) {
            const auto& s=samples[i];
            if (!mode.empty())
                std::cout << "prepare," << first+i << ',' << s.allocated << ','
                          << s.generated << ',' << s.sent << '\n';
            std::cout << "case," << first+i << ',' << s.ready << ',' << s.solved << ','
                      << s.gathered << ',' << s.checked << ',' << s.errors[0] << ',' << s.errors[1] << '\n';
        }
    }
}
