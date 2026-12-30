#include "heat2d/mixed_omp.hpp"
#include "mixed_step.hpp"
#include <omp.h>
#include <utility>

namespace heat2d {
int advance_mixed_omp(Field& field, int steps, double alpha, double k, double dt,
                      double dx, double dy, Mixed bc)
{
    const auto kernel = detail::mixed_step(steps,alpha,k,dt,dx,dy,bc);
    const int cols = field.cols(), rows = field.rows();
    double* old = field.exchange_data();
    double* next = field.next();
    int threads = 0;
    kernel.project(old,cols,0,rows,rows);
    #pragma omp parallel default(none) shared(kernel,threads) firstprivate(old,next,steps,cols,rows)
    {
        #pragma omp master
        threads = omp_get_num_threads();
        for (int step=0; step<steps; ++step) {
            #pragma omp for schedule(static)
            for (int j=0; j<rows; ++j) {
                const auto offset = static_cast<std::size_t>(j)*cols;
                kernel.row(old+offset,next+offset,cols,j,rows);
            }
            // One implicit barrier completes all rows. Only the pointers
            // are private, so this swap needs no second synchronization.
            std::swap(old,next);
        }
    }
    if (steps%2) field.swap_buffers();
    return threads;
}
} // namespace heat2d
