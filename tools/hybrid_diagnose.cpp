#include "../src/mpi_hybrid.hpp"
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include <array>
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

// One independent read + write per double. Use the same team size,
// allocation shape and number of owned rows as the stencil.
void stream(Field& f, int threads, int steps)
{
    const int stride = f.cols(), rows = f.rows()-2;
    double* old = f.exchange_data();
    double* dest = f.next();
    int actual = 0;
    #pragma omp parallel num_threads(threads) default(none) shared(actual) \
        firstprivate(old, dest, rows, stride, steps)
    {
        #pragma omp master
        actual = omp_get_num_threads();
        for (int s = 0; s < steps; ++s) {
            #pragma omp for schedule(static)
            for (int j = 1; j <= rows; ++j) {
                const auto k = static_cast<std::size_t>(j)*stride;
                #pragma omp simd
                for (int i = 1; i < stride-1; ++i)
                    dest[k+i] = old[k+i] + 1;
            }
            std::swap(old, dest);
        }
    }
    if (actual != threads)
        throw std::runtime_error("wrong stream team size");
    if (steps%2) f.swap_buffers();
}

void barriers(int threads, int count)
{
    int actual = 0;
    #pragma omp parallel num_threads(threads) default(none) shared(actual) firstprivate(count)
    {
        #pragma omp master
        actual = omp_get_num_threads();
        for (int i = 0; i < count; ++i) {
            #pragma omp barrier
        }
    }
    if (actual != threads)
        throw std::runtime_error("wrong barrier team size");
}

void measure(World w, int n, int steps, int threads, bool reverse)
{
    const auto r = experiment_rate(n,n);
    const int cols = n+2;
    const Partition part(w, cols, n);
    std::optional<Field> ref, result;
    if (!w.rank) {
        ref = experiment_field(n,n);
        result.emplace(cols,cols);
    }
    Field initial(cols,part.owned+2);
    scatter(w, part, ref ? &*ref : nullptr, initial);
    if (!w.rank) {
        advance(*ref, r, steps);
        if (!(ref->at(n/2+1,n/2+1)>0))
            throw std::runtime_error("degenerate serial reference");
        std::cout << "repeat,position,variant,iterations,rank,seconds,max_s,exchange_s,"
                     "ready_s,compute_s,finish_s,max_abs_diff\n" << std::setprecision(17);
    }
    constexpr std::array schedules{Schedule::baseline, Schedule::split, Schedule::overlap};
    constexpr std::array names{"baseline","split","overlap","p_baseline","p_split","p_overlap",
                               "stream","halo","barrier"};
    using Record = std::array<double,5>;
    std::vector<Record> records(w.size);
    std::vector<HybridTimes> stats(threads);
    for (int trial = 0; trial <= 5; ++trial) {
        for (int pos = 0; pos < 9; ++pos) {
            // Rotate the three uninstrumented solves together. The probes
            // run separately and do not enter the reported solve medians.
            const int slot = (pos+trial)%3;
            const int idx = (pos/3)*3 + (reverse ? 2-slot : slot);
            const bool profiled = idx>=3 && idx<6;
            const int count = idx == 7 ? 512 : idx == 8 ? 2048 : steps;
            Field f = initial;
            if (idx==6 || idx==7)
                std::fill_n(f.exchange_data()+cols, part.owned*cols, double(w.rank+1));
            MPI_Barrier(MPI_COMM_WORLD);
            const double start = MPI_Wtime();
            if (idx < 3)
                advance_partition(f,part,r,count,Hybrid{threads,schedules[idx]});
            else if (profiled)
                advance_partition<true>(f,part,r,count,Hybrid{threads,schedules[idx-3]},stats.data());
            else if (idx == 6)
                stream(f,threads,count);
            else if (idx == 7) {
                for (int i=0; i<count; ++i)
                    exchange(f,part);
            } else
                barriers(threads,count);
            const double elapsed = MPI_Wtime()-start;
            double slowest = 0;
            MPI_Reduce(&elapsed,&slowest,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
            Record row{elapsed,0,0,0,0};
            if (profiled) {
                // Exchange is primary-thread time. Other columns are team
                // means, so the corresponding mean MPI cost is exchange/T.
                row[1] = stats[0].exchange;
                for (const auto& t : stats) {
                    row[2] += t.ready/threads;
                    row[3] += t.compute/threads;
                    row[4] += t.finish/threads;
                }
            }
            MPI_Gather(row.data(),5,MPI_DOUBLE,records.data(),5,MPI_DOUBLE,0,MPI_COMM_WORLD);
            double diff = 0;
            if (idx < 6) {
                gather(w,part,f,result ? &*result : nullptr);
                if (!w.rank)
                    diff = max_difference(*result,*ref);
            } else if (idx == 6) {
                for (int j=1; j<=part.owned; ++j)
                    for (int i=1; i<=n; ++i)
                        if (f.at(i,j) != w.rank+1+steps)
                            throw std::runtime_error("stream mismatch");
            } else if (idx == 7) {
                for (int i=0; i<cols; ++i)
                    if (f.at(i,0) != w.rank ||
                        f.at(i,part.owned+1) != (w.rank+1 == w.size ? 0 : w.rank+2))
                        throw std::runtime_error("halo mismatch");
            }
            if (diff > 1e-12)
                throw std::runtime_error("hybrid differs from serial");
            if (w.rank || trial == 0) continue;
            for (int rank=0; rank<w.size; ++rank) {
                const auto& a = records[rank];
                std::cout << trial << ',' << pos+1 << ',' << names[idx] << ',' << count << ','
                          << rank << ',' << a[0] << ',' << slowest << ',' << a[1] << ','
                          << a[2] << ',' << a[3] << ',' << a[4] << ',' << diff << '\n';
            }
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
        if (argc != 5)
            throw std::invalid_argument("usage: hybrid_diagnose N steps threads forward|reverse");
        const int steps = parse<int>(argv[2]), threads = parse<int>(argv[3]);
        const std::string_view order = argv[4];
        if (steps < 1 || steps > 1000000000 || threads < 1 || threads > 1024 ||
            (order != "forward" && order != "reverse"))
            throw std::invalid_argument("invalid steps, threads or order");
        measure(w,parse<int>(argv[1]),steps,threads,order=="reverse");
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
