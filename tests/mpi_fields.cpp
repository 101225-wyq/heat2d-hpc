#include "../src/mpi_overlap.hpp"
#include "heat2d/experiment.hpp"
#include "heat2d/simd.hpp"
#include <algorithm>
#include <iostream>
#include <vector>

int main(int argc, char** argv)
{
    using namespace heat2d;
    using namespace heat2d::distributed;
    MPI_Init(&argc, &argv);
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &w.size);
    try {
        int cases = 0;
        double worst = 0;
        std::vector<Scheme> variants;
        for (auto mode : {Exchange::blocking, Exchange::immediate, Exchange::split, Exchange::overlap})
            for (bool simd : {false, true})
                variants.push_back(scheme(mode, simd));
        const auto scalar = select_kernel("scalar");
        for (int nx : {1, 2, 3, 4, 5, 6, 7, 257, 1025}) {
            for (int ny : {w.size, 2*w.size, 2*w.size+1, 3*w.size+2}) {
                const Partition part(w, nx + 2, ny);
                const auto r = experiment_rate(nx, ny);
                Field global = experiment_field(nx, ny);
                // The perturbation is on the last owned row of rank 0.
                global.set_inside(nx, part.counts[0]/(nx+2), -0.75);
                Field local(nx + 2, part.owned + 2);
                scatter(w, part, &global, local);
                for (int steps : {0, 1, 2, 7, 18}) {
                    Field ref = global;
                    scalar(ref, r, steps);
                    for (const auto op : variants) {
                        for (bool profile : {false, true}) {
                            Field f = local;
                            const auto* expected = steps % 2 ? f.next() : f.exchange_data();
                            if (profile)
                                advance_partition<true>(f, part, r, steps, op);
                            else
                                advance_partition(f, part, r, steps, op);
                            if (f.current() != expected)
                                throw std::runtime_error("wrong local buffer");
                            Field result(nx+2, ny+2);
                            // Gather only owned rows. Halos hold older neighbour data.
                            for (int level = 0; level < 2; ++level) {
                                gather(w, part, f, &result);
                                if (w.rank == 0) {
                                    const double diff = max_difference(result, ref);
                                    if (!(diff <= 1e-12))
                                        throw std::runtime_error("MPI field mismatch");
                                    worst = std::max(worst, diff);
                                }
                                f.swap_buffers();
                                ref.swap_buffers();
                            }
                            ++cases;
                        }
                    }
                }
            }
        }
        if (w.rank == 0)
            std::cout << "ranks=" << w.size << " cases=" << cases << " max_abs_diff=" << worst << '\n';
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
