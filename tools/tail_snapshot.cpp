// The first include directory selects the snapshot. Compile this same driver twice.
#include <mpi_hybrid.hpp>
#include "heat2d/case.hpp"
#include "heat2d/experiment.hpp"
#include <iomanip>
#include <iostream>
#include <optional>

using namespace heat2d;
using namespace heat2d::distributed;

int main(int argc, char** argv)
{
    if (!init_funneled(&argc, &argv)) return 1;
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &w.size);
    try {
        if (argc != 6 || w.size != 4 || parse<int>(argv[1]) != 2048 ||
            parse<int>(argv[2]) != 2048 || parse<int>(argv[3]) != 96 || parse<int>(argv[4]) != 2)
            throw std::invalid_argument("expected 4 ranks and arguments 2048 2048 96 2 BATCH");
        constexpr int n = 2048, steps = 96;
        const Partition part(w, n+2, n);
        const auto rate = experiment_rate(n, n);
        const Hybrid plan{2, Schedule::adaptive, nullptr, false};
        std::optional<Field> reference, result;
        if (!w.rank) {
            reference = experiment_field(n, n);
            result.emplace(n+2, n+2);
            std::cout << std::setprecision(17);
        }
        Field initial(n+2, part.owned+2);
        scatter(w, part, reference ? &*reference : nullptr, initial);
        if (!w.rank) advance(*reference, rate, steps);
        Field f = initial;
        for (int rep = 0; rep <= 8; ++rep) {
            f = initial;
            MPI_Barrier(MPI_COMM_WORLD);
            const double start = MPI_Wtime();
            advance_partition(f, part, rate, steps, plan);
            const double elapsed = MPI_Wtime() - start;
            double wall = 0, diff[2]{};
            MPI_Reduce(&elapsed, &wall, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
            for (double& error : diff) {
                gather(w, part, f, result ? &*result : nullptr);
                if (!w.rank) {
                    error = max_difference(*result, *reference);
                    if (!(error >= 0 && error <= 1e-12))
                        throw std::runtime_error("two-layer serial comparison failed");
                    reference->swap_buffers();
                }
                f.swap_buffers();
            }
            if (rep && !w.rank)
                std::cout << argv[5] << ',' << rep << ',' << wall << ','
                          << diff[0] << ',' << diff[1] << '\n';
        }
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
