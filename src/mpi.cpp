#include "heat2d/experiment.hpp"
#include "heat2d/case.hpp"
#ifdef HEAT2D_HYBRID
#include "mpi_hybrid.hpp"
#else
#include "mpi_overlap.hpp"
#endif
#include "verify.hpp"
#include <sstream>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using namespace heat2d;

using namespace heat2d::distributed;

// No mode or measured repetitions means one regression. A prescribed
// pulse/sine case computes only the distributed solution and prints it.
template<class Kernel>
void run(World w, Kernel kernel, int nx, int ny, int steps, int repeats = 0,
         std::string_view mode = {}, double dt = 0)
{
    const int cols = nx + 2;
    const Partition part(w, cols, ny);
    const bool solve = !mode.empty();
    const auto rate = solve ? Diffusion(1, dt, 1.0 / (nx + 1), 1.0 / (ny + 1))
                            : experiment_rate(nx, ny);
    const bool benchmark = repeats > 0;
    std::optional<Field> reference, gathered;
    if (w.rank == 0) {
        if (solve) {
            reference = initial_field(mode, nx + 1);
        } else if (benchmark) {
            reference = experiment_field(nx, ny);
        } else {
            reference.emplace(cols, ny + 2);
            reference->set_inside(2, std::min(3, ny), 1.0);
        }
    }

    Field initial(cols, part.owned + 2);
    scatter(w, part, reference ? &*reference : nullptr, initial);
    if (w.rank == 0) {
        if (solve) {
            gathered = std::move(reference);
        } else {
            gathered.emplace(cols, ny + 2);
            advance(*reference, rate, steps);
        }
        if (benchmark)
            std::cout << "repeat,seconds,max_abs_diff\n" << std::setprecision(17);
    }

    for (int rep = 0; rep <= repeats; ++rep) {
        Field f = initial;
        MPI_Barrier(MPI_COMM_WORLD);
        const double start = MPI_Wtime();
        advance_partition(f, part, rate, steps, kernel);
        const double elapsed = MPI_Wtime() - start;
        double slowest = 0;
        MPI_Reduce(&elapsed, &slowest, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
        gather(w, part, f, gathered ? &*gathered : nullptr);
        if (w.rank == 0) {
            if (solve) {
                write_field(std::cout, *gathered);
                return;
            }
            const double diff = max_difference(*reference, *gathered);
            if (diff > 1e-12)
                throw std::runtime_error("MPI field differs from serial by more than 1e-12");
            if (!benchmark)
                std::cout << "ranks=" << w.size << " nx=" << nx << " ny=" << ny
                          << " steps=" << steps << " max_abs_diff=" << diff << '\n';
            else if (rep > 0)
                std::cout << rep << ',' << slowest << ',' << diff << '\n';
        }
    }
}

int positive(std::string_view arg, int limit)
{
    const int value = parse<int>(arg);
    if (value < 1 || value > limit)
        throw std::invalid_argument("expected a positive integer within limits");
    return value;
}
}

int main(int argc, char** argv)
{
#ifdef HEAT2D_HYBRID
    if (!init_funneled(&argc, &argv)) {
        std::cerr << "hybrid solver requires MPI_THREAD_FUNNELED or higher\n";
        return 1;
    }
#else
    MPI_Init(&argc, &argv);
#endif
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &w.size);
    int status = 0;
    try {
#ifdef HEAT2D_HYBRID
        constexpr auto usage = "usage: heat2d_hybrid --threads T [--schedule MODE] [--adjust-at STEPS] [--relax-cap] "
                               "[verify | NX NY STEPS REPEATS | (pulse|sine) N steps dt]";
        if (argc < 3 || std::string_view(argv[1]) != "--threads")
            throw std::invalid_argument(usage);
        Hybrid kernel{positive(argv[2], 1024)};
        argv += 2;
        argc -= 2;
        if (argc > 2 && std::string_view(argv[1]) == "--schedule") {
            kernel.schedule = parse_schedule(argv[2]);
            argv += 2;
            argc -= 2;
        }
        if (argc > 1 && std::string_view(argv[1]) == "--adjust-at") {
            if (argc < 3 || kernel.schedule != Schedule::steady8)
                throw std::invalid_argument("--adjust-at requires --schedule adaptive-block8 and a step list");
            kernel.timing = Block8Timing(argv[2]);
            argv += 2;
            argc -= 2;
        }
        if (argc > 1 && std::string_view(argv[1]) == "--relax-cap") {
            if (kernel.schedule != Schedule::steady8)
                throw std::invalid_argument("--relax-cap requires --schedule adaptive-block8");
            kernel.timing.relax_cap = true;
            ++argv;
            --argc;
        }
        if (argc > 1 && std::string_view(argv[1]).substr(0, 2) == "--")
            throw std::invalid_argument("hybrid expects --threads T [--schedule MODE] and uses blocking exchange");
#else
        constexpr auto usage = "usage: heat2d_mpi [--simd] [--exchange MODE] [--require-ranks N] "
                               "[verify | NX NY STEPS REPEATS | (pulse|sine) N steps dt]";
        bool simd = false, exchange_given = false;
        int required_ranks = 0;
        Exchange method = Exchange::blocking;
        while (argc > 1) {
            const std::string_view flag = argv[1];
            if (flag == "--simd" && !simd) {
                simd = true;
            } else if (flag == "--exchange" && !exchange_given && argc > 2) {
                method = parse_exchange(argv[2]);
                exchange_given = true;
                ++argv;
                --argc;
            } else if (flag == "--require-ranks" && required_ranks == 0 && argc > 2) {
                required_ranks = parse<int>(argv[2]);
                if (required_ranks < 1)
                    throw std::invalid_argument("--require-ranks needs a positive integer");
                ++argv;
                --argc;
            } else if (flag.substr(0, 2) == "--") {
                throw std::invalid_argument("unknown, repeated or incomplete MPI option");
            } else {
                break;
            }
            ++argv;
            --argc;
        }
        if (required_ranks && required_ranks != w.size)
            throw std::invalid_argument("--require-ranks requested " + std::to_string(required_ranks)
                + " but MPI_COMM_WORLD has " + std::to_string(w.size)
                + ". Check the MPI launcher and process count.");
        const auto kernel = scheme(method, simd);
#endif
        const std::string_view mode = argc > 1 ? argv[1] : "";
        if (argc == 1) {
            // Correct final values alone cannot detect a different remainder policy.
            if (w.size == 3) {
                const Partition test(w, 12, 7);
                if (test.counts != std::vector<int>{36, 24, 24} ||
                    test.offsets != std::vector<int>{12, 48, 72})
                    throw std::runtime_error("unexpected three-rank row partition");
            }
            run(w, kernel, 10, 7, 5);
            run(w, kernel, 8, w.size, 4);
        } else if (argc == 2 && mode == "verify") {
            if (w.size > 16)
                throw std::invalid_argument("verification supports up to 16 ranks");
            std::ostringstream out;
            verify(out, {}, [&](Field& global, Diffusion r, int steps) {
                const Partition part(w, global.cols(), global.rows() - 2);
                Field f(global.cols(), part.owned + 2);
                scatter(w, part, &global, f);
                advance_partition(f, part, r, steps, kernel);
                gather(w, part, f, &global);
                // Only verification replicates the small final field.
                MPI_Bcast(global.exchange_data(), global.rows() * global.cols(),
                          MPI_DOUBLE, 0, MPI_COMM_WORLD);
            }, w.size == 16 ? 32 : 16);
            if (w.rank == 0)
                std::cout << out.str();
        } else if (argc == 5 && (mode == "pulse" || mode == "sine")) {
            const int n = parse<int>(argv[2]);
            const int steps = parse<int>(argv[3]);
            if (n < 2 || n > 8192 || steps < 0)
                throw std::invalid_argument("require 2 <= N <= 8192 and steps >= 0");
            run(w, kernel, n - 1, n - 1, steps, 0, mode, parse<double>(argv[4]));
        } else if (argc == 5) {
            run(w, kernel, positive(argv[1], 8192), positive(argv[2], 8192),
                positive(argv[3], 1000000000), positive(argv[4], 10000));
        } else {
            throw std::invalid_argument(usage);
        }
    } catch (const std::invalid_argument& e) {
        // All ranks reject identical input before any collective.
        if (w.rank == 0)
            std::cerr << e.what() << '\n';
        status = 2;
    } catch (const std::exception& e) {
        std::cerr << "rank " << w.rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
    return status;
}
