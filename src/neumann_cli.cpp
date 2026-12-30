#include "heat2d/case.hpp"
#include "heat2d/neumann.hpp"
#include <iostream>

namespace {
using namespace heat2d;

// Exact solution for alpha=1. Its quadratic part gives different, constant
// outward derivatives on every side. The cosine mode has zero normal derivative.
Field solution(int n, double t, double amplitude)
{
    Field f(n+1,n+1);
    for (int j=0; j<=n; ++j) {
        const double y = static_cast<double>(j)/n;
        for (int i=0; i<=n; ++i) {
            const double x = static_cast<double>(i)/n;
            f.exchange_data()[j*(n+1)+i] = 1+x*x+0.5*y*y+x-0.25*y+3*t
                + amplitude*std::cos(pi*x)*std::cos(2*pi*y);
        }
    }
    return f;
}

void verify()
{
    std::cout << "N,steps,dt,time,max_error,discrete_error,order\n" << std::setprecision(17);
    constexpr double end = 1.0/64;
    const double decay = std::exp(-5*pi*pi*end);
    double previous = 0;
    for (int n : {16,32,64,128}) {
        const double h = 1.0/n, dt = h*h/8;
        const int steps = n*n/8;
        auto f = solution(n,0,1);
        advance_neumann(f,steps,1,dt,h,h,{-1,3,0.25,0.75});
        const double error = max_difference(f,solution(n,end,decay));
        const double g = 1-0.5*(std::pow(std::sin(pi/(2*n)),2)+std::pow(std::sin(pi/n),2));
        const double discrete = max_difference(f,solution(n,end,std::pow(g,steps)));
        if (!(error>0 && discrete<=1e-12 && steps*dt==end))
            throw std::runtime_error("Neumann eigenmode or time mismatch");
        std::cout << n << ',' << steps << ',' << dt << ',' << end << ','
                  << error << ',' << discrete << ',';
        if (previous>0) {
            const double order = std::log2(previous/error);
            if (!(order>1.9 && order<2.1))
                throw std::runtime_error("Neumann order outside (1.9,2.1)");
            std::cout << order;
        }
        std::cout << '\n';
        previous = error;
    }
}
}

int main(int argc, char** argv)
{
    using namespace heat2d;
    try {
        if (argc==2 && std::string_view(argv[1])=="verify") {
            verify();
            return 0;
        }
        if (argc!=8 || std::string_view(argv[1])!="pulse")
            throw std::invalid_argument("verify | pulse N STEPS LEFT RIGHT BOTTOM TOP");
        const int n = parse<int>(argv[2]), steps = parse<int>(argv[3]);
        const Neumann g{parse<double>(argv[4]),parse<double>(argv[5]),
                        parse<double>(argv[6]),parse<double>(argv[7])};
        auto field = initial_field("pulse",n);
        const double h = 1.0/n;
        advance_neumann(field,steps,1,h*h/8,h,h,g);
        write_field(std::cout,field);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
