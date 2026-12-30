#include "mpi_affinity.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/simd.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <optional>

namespace {
using namespace heat2d;
using namespace heat2d::distributed;

void measure(World w, int n, int steps, int cpu)
{
    const int cols = n + 2;
    const Partition part(w, cols, n);
    const auto r = experiment_rate(n, n);
    const auto wide = select_kernel("auto256");
    std::optional<Field> ref, result;
    if (!w.rank) {
        ref = experiment_field(n, n);
        result.emplace(cols, cols);
    }
    Field local(cols, part.owned + 2);
    scatter(w, part, ref ? &*ref : nullptr, local);
    if (!w.rank) {
        select_kernel("scalar")(*ref, r, steps);
        if (!(ref->at(n/2+1, n/2+1) > 0))
            throw std::runtime_error("decayed reference");
        std::cout << "n,steps,p,variant,repeat,position,rank,cpu,rows,iterations,seconds,"
                     "max_s,exchange_s,compute_s,max_abs_diff\n" << std::setprecision(17);
    }
    using Record = std::array<double, 4>;
    std::vector<Record> records(w.size);
    constexpr std::array<std::string_view, 4> names{"mpi", "mpi_simd", "profile", "halo"};
    for (int trial = 0; trial <= 5; ++trial) {
        for (std::size_t pos = 0; pos < names.size(); ++pos) {
            const auto name = names[(pos+trial) % names.size()];
            const bool halo = name == "halo", profile = name == "profile";
            const int iterations = halo ? 512 : steps;
            const auto kernel = name == "mpi" ? advance : wide;
            Field f = local;
            if (halo) {
                // Fixed, identifiable rows. No stencil, no per-step barriers.
                auto* base = f.exchange_data();
                std::fill_n(base + cols, cols, w.rank+1.0);
                std::fill_n(base + part.owned*cols, cols, w.rank+1.0);
            }
            Phases times;
            MPI_Barrier(MPI_COMM_WORLD);
            const double start = MPI_Wtime();
            if (halo) {
                for (int k = 0; k < iterations; ++k)
                    exchange(f, part);
            } else if (profile) {
                times = advance_local<true>(f, part, r, steps, kernel);
            } else {
                advance_local(f, part, r, steps, kernel);
            }
            const double elapsed = MPI_Wtime() - start;
            if (current_cpu() != cpu || !(elapsed > 0))
                throw std::runtime_error("affinity changed or invalid time");
            double slowest = 0;
            MPI_Reduce(&elapsed, &slowest, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
            const Record row{elapsed, times.exchange_s, times.compute_s, double(cpu)};
            MPI_Gather(row.data(), 4, MPI_DOUBLE, records.data(), 4, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            if (halo) {
                for (int i = 0; i < cols; ++i) {
                    if (f.at(i, 0) != w.rank || f.at(i, part.owned+1) !=
                        (w.rank+1 == w.size ? 0 : w.rank+2))
                        throw std::runtime_error("wrong halo payload");
                }
            } else {
                gather(w, part, f, result ? &*result : nullptr);
            }
            if (w.rank)
                continue;
            const double diff = halo ? 0 : max_difference(*result, *ref);
            if (!(diff <= 1e-12))
                throw std::runtime_error("MPI differs from scalar");
            if (trial == 0)
                continue;
            for (int rank = 0; rank < w.size; ++rank) {
                const auto& data = records[rank];
                std::cout << n << ',' << steps << ',' << w.size << ',' << name << ','
                          << trial << ',' << pos+1 << ',' << rank << ',' << int(data[3]) << ','
                          << part.counts[rank]/cols << ',' << iterations << ',' << data[0] << ','
                          << slowest << ',' << data[1] << ',' << data[2] << ',' << diff << '\n';
            }
        }
    }
}
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &w.size);
    try {
        if (argc != w.size + 3)
            throw std::invalid_argument("usage: heat2d_mpi_scale N steps cpu0 [cpu1 ...]");
        const int n = parse<int>(argv[1]), steps = parse<int>(argv[2]);
        check_size(n, n);
        if (steps < 1)
            throw std::invalid_argument("expected positive steps");
        measure(w, n, steps, pin(w, argv + 3));
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
