#include "heat2d/neumann.hpp"
#include "check.hpp"
#include <cmath>
#include <limits>

namespace {
using namespace heat2d;
constexpr double dx = 0.25, dy = 0.125, alpha = 2, dt = 1.0/512;
constexpr double tol = 1e-12;

// u_t = alpha * Laplacian(u) = alpha. The centered differences and
// forward Euler step are exact for this polynomial, including corners.
double exact(double x, double y, int step)
{
    return x*x - 0.5*y*y + 2*x + 3*y + alpha*dt*step;
}

void polynomial()
{
    Field initial(8, 5); // Lx = 7/4, Ly = 1/2
    const Neumann gradient{-2, 5.5, -3, 2.5};
    for (int j = 0; j < initial.rows(); ++j)
        for (int i = 0; i < initial.cols(); ++i)
            initial.exchange_data()[j*initial.cols()+i] = exact(i*dx, j*dy, 0);
    for (int steps : {0, 1, 2, 17, 32}) {
        Field f = initial;
        advance_neumann(f, steps, alpha, dt, dx, dy, gradient);
        for (int j = 0; j < f.rows(); ++j)
            for (int i = 0; i < f.cols(); ++i) {
                CHECK(std::abs(f.at(i,j) - exact(i*dx, j*dy, steps)) <= tol);
                if (steps > 0)
                    CHECK(std::abs(f.next()[j*f.cols()+i] - exact(i*dx, j*dy, steps-1)) <= tol);
            }
    }
}

// Boundary nodes carry half a cell on each boundary axis.
double integral(const Field& f)
{
    double sum = 0;
    for (int j = 0; j < f.rows(); ++j) {
        const double wy = (j == 0 || j == f.rows()-1) ? 0.5 : 1;
        for (int i = 0; i < f.cols(); ++i) {
            const double wx = (i == 0 || i == f.cols()-1) ? 0.5 : 1;
            sum += wx * wy * f.at(i,j);
        }
    }
    return dx * dy * sum;
}

void heat_balance(Neumann g)
{
    Field f(11, 6);
    f.set_inside(4, 2, 3);
    f.exchange_data()[0] = 2;
    f.exchange_data()[f.cols()-1] = -1;
    const double start = integral(f);
    const double lx = dx*(f.cols()-1), ly = dy*(f.rows()-1);
    const double change = alpha*dt*(ly*(g.left+g.right) + lx*(g.bottom+g.top));
    for (int k = 1; k <= 37; ++k) {
        advance_neumann(f, 1, alpha, dt, dx, dy, g);
        CHECK(std::abs(integral(f) - (start + k*change)) <= tol);
    }
}

void small_insulated()
{
    Field f(3, 3);
    f.set_inside(1, 1, 1);
    for (int step : {1, 2}) {
        advance_neumann(f, 1, 1, 0.25, 1, 1);
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 3; ++i)
                CHECK(f.at(i,j) == ((i+j+step)%2 == 0 ? 0.5 : 0.0));
    }
}

void invalid_inputs()
{
    Field f(3, 3);
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    must_throw<std::invalid_argument>([&] { advance_neumann(f, -1, 1, 0.125, 1, 1); });
    must_throw<std::invalid_argument>([&] { advance_neumann(f, 1, 1, 0.26, 1, 1); });
    for (double h : {0., -1., inf, nan}) {
        must_throw<std::invalid_argument>([&] { advance_neumann(f, 1, 1, 0.125, h, 1); });
        must_throw<std::invalid_argument>([&] { advance_neumann(f, 1, 1, 0.125, 1, h); });
    }
    for (double bad : {inf, -inf, nan})
        for (Neumann g : {Neumann{bad,0,0,0}, Neumann{0,bad,0,0},
                          Neumann{0,0,bad,0}, Neumann{0,0,0,bad}})
            must_throw<std::invalid_argument>([&] { advance_neumann(f, 1, 1, 0.125, 1, 1, g); });
}
}

int main()
{
    polynomial();
    heat_balance({});
    heat_balance({1, -0.5, 0.75, -2});
    small_insulated();
    invalid_inputs();
}
