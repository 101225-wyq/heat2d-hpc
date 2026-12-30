#include "implicit_system.hpp"
#include "material_detail.hpp"
#include "nonuniform_step.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace heat2d::detail {
namespace {
constexpr auto prescribed=std::numeric_limits<std::size_t>::max();

struct Wall {
    std::optional<double> fixed;
    long double loss=0, input=0;
    void add(const Boundary& face, long double area, double k)
    {
        if (const auto* d=std::get_if<Dirichlet>(&face)) {
            if (fixed && *fixed!=d->temperature)
                throw std::invalid_argument("conflicting Dirichlet values at a corner");
            fixed=checked_coefficient(d->temperature);
        } else if (const auto* n=std::get_if<NormalGradient>(&face)) {
            input+=area*k*checked_coefficient(n->g);
        } else {
            const auto c=std::get<Convection>(face);
            if (!(c.h>=0 && std::isfinite(c.h)))
                throw std::invalid_argument("expected finite nonnegative h");
            loss+=area*c.h;
            input+=area*c.h*checked_coefficient(c.ambient);
        }
    }
};

Wall boundary(const RectilinearGrid& g, const Mixed& bc, int i, int j, double k)
{
    Wall w;
    if (i==0) w.add(bc.left,g.y.width(j),k);
    if (i==g.x.size()-1) w.add(bc.right,g.y.width(j),k);
    if (j==0) w.add(bc.bottom,g.x.width(i),k);
    if (j==g.y.size()-1) w.add(bc.top,g.x.width(i),k);
    return w;
}
} // namespace

ImplicitSystem assemble_implicit(const RectilinearGrid& g, const MaterialMap& map,
                                 const Mixed& bc, double dt)
{
    validate_materials(g,map);
    if (!(dt>0 && std::isfinite(dt))) throw std::invalid_argument("expected finite positive dt");
    const int nx=g.x.size(), ny=g.y.size();
    ImplicitSystem a;
    std::vector<std::size_t> index(map.size(),prescribed);
    std::vector<Wall> walls(map.size());
    for (int j=0; j<ny; ++j) {
        for (int i=0; i<nx; ++i) {
            const auto p=static_cast<std::size_t>(j)*nx+i;
            walls[p]=boundary(g,bc,i,j,map[p].conductivity);
            if (walls[p].fixed) {
                a.fixed.emplace_back(p,*walls[p].fixed);
            } else {
                index[p]=a.nodes.size();
                a.nodes.push_back(p);
            }
        }
    }

    // Assemble M + dt*K in energy units. Dividing each row by its mass
    // would destroy symmetry on a stretched or heterogeneous grid.
    for (auto p : a.nodes) {
        const int i=p%nx, j=p/nx;
        const long double dx=g.x.width(i), dy=g.y.width(j);
        const auto& m=map[p];
        const double mass=checked_coefficient(dx*dy*m.capacity);
        long double diag=mass+dt*walls[p].loss;
        long double rhs=dt*(dx*dy*m.source+walls[p].input);
        long double off_sum=0;
        auto append=[&](std::size_t col, double value) {
            a.columns.push_back(col);
            a.values.push_back(value);
        };
        auto link=[&](std::size_t q, long double area, double gap) {
            const double weight=checked_coefficient(dt*area*harmonic(m.conductivity,map[q].conductivity)/gap);
            diag+=weight;
            if (index[q]==prescribed) {
                rhs+=static_cast<long double>(weight)*(*walls[q].fixed);
            } else {
                append(index[q],-weight);
                off_sum+=weight;
            }
        };
        if (j) link(p-nx,dx,g.y.spacing(j-1));
        if (i) link(p-1,dy,g.x.spacing(i-1));
        const auto center=a.values.size();
        append(index[p],0);
        if (i+1<nx) link(p+1,dy,g.x.spacing(i));
        if (j+1<ny) link(p+nx,dx,g.y.spacing(j));
        const double diagonal=checked_coefficient(diag);
        if (!(diagonal>off_sum))
            throw std::invalid_argument("lost diagonal dominance in double precision, reduce dt");
        a.values[center]=diagonal;
        a.diagonal.push_back(diagonal);
        a.offsets.push_back(a.values.size());
        a.mass.push_back(mass);
        a.forcing.push_back(checked_coefficient(rhs));
    }
    return a;
}
} // namespace heat2d::detail
