#include "check.hpp"
#include "heat2d/implicit.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace heat2d;
using Real=long double;

// Rebuild measures from coordinates. Do not use the production stencil.
Real width(const Axis& a, int i)
{
    const Real center=a.node(i);
    const Real left=i ? (center+a.node(i-1))/2 : center;
    const Real right=i+1<a.size() ? (center+a.node(i+1))/2 : center;
    return right-left;
}

void record(Real& peak, Real residual)
{
    CHECK(std::isfinite(residual));
    peak=std::max(peak,std::abs(residual));
}

struct Audit {
    double tolerance;
    int first_zero=0, zero_steps=0;
    long long iterations=0;
    Real cumulative_at_first_zero=0;
    Real peak=0;
    bool within_budget=false;
};

Audit audit(const char* name, const Mixed& bc, bool heat, double tolerance,
            Preconditioner pc, bool diagnostic=false)
{
    const RectilinearGrid g{Axis({0,.09,.22,.46,.63,.97,1.2}),Axis({0,.07,.31,.52,.7})};
    const int nx=g.x.size(), ny=g.y.size();
    // An L-shaped interface crosses both orientations. Regions have
    // different heat capacities and opposite source signs.
    auto region=[](int i, int j) { return int(i>=3 && j>=2); };
    Field f(nx,ny);
    MaterialMap map;
    for (int j=0; j<ny; ++j)
        for (int i=0; i<nx; ++i) {
            map.push_back(region(i,j) ? Material{8,3,heat ? -5. : 0.}
                                      : Material{1,2,heat ? 12. : 0.});
            f.exchange_data()[j*nx+i]=25+i-2*j;
        }
    const bool implicit=tolerance>0;
    Audit result{tolerance};
    const double dt=(implicit ? 8. : .8)*material_dt_limit(g,map,bc);
    const auto advance=[&](Field& state, int count) {
        if (implicit) return advance_implicit(state,count,dt,g,map,bc,{tolerance,500,pc}).iterations;
        advance_material(state,count,dt,g,map,bc);
        return 0LL;
    };
    advance(f,0);
    Field batch=f;
    Real node=0, part=0, global=0, cumulative=0, initial=0;
    Real input=0, output=0, cross=0, thermostat=0;
    constexpr int steps=200;
    for (int step=0; step<steps; ++step) {
        const auto iterations=advance(f,1);
        result.iterations+=iterations;
        const auto* old=f.next();
        // Backward Euler evaluates all face powers on the accepted new layer.
        const auto* flux=implicit ? f.current() : old;
        Real before=0, after=0, supplied=0, released=0, balance[2]={}, cut[2]={};
        for (int j=0; j<ny; ++j) {
            for (int i=0; i<nx; ++i) {
                const int p=j*nx+i, group=region(i,j);
                const Real t=old[p], u=f.current()[p], k=map[p].conductivity;
                const Real dx=width(g.x,i), dy=width(g.y,j), area=dx*dy;
                const Real mass=area*map[p].capacity, power=area*map[p].source;
                Real outward=0, surface=0;
                bool fixed=false;
                auto face=[&](const Boundary& side, Real length) {
                    if (const auto* d=std::get_if<Dirichlet>(&side)) {
                        CHECK(t==d->temperature && u==t);
                        fixed=true;
                    } else if (const auto* n=std::get_if<NormalGradient>(&side)) {
                        surface-=length*k*n->g;
                    } else {
                        const auto r=std::get<Convection>(side);
                        surface+=length*r.h*(flux[p]-r.ambient);
                    }
                };
                auto link=[&](int a, int b, Real length) {
                    const int q=b*nx+a;
                    const Axis& axis=i==a ? g.y : g.x;
                    const Real x=axis.node(i==a ? j : i), y=axis.node(i==a ? b : a);
                    const Real midpoint=(x+y)/2;
                    const Real resistance=std::abs(x-midpoint)/k+std::abs(y-midpoint)/map[q].conductivity;
                    const Real flow=length*(static_cast<Real>(flux[p])-flux[q])/resistance;
                    outward+=flow;
                    if (group!=region(a,b)) {
                        cut[group]+=flow;
                        if (!group) cross+=dt*std::abs(flow);
                    }
                };
                if (i) link(i-1,j,dy); else face(bc.left,dy);
                if (i+1<nx) link(i+1,j,dy); else face(bc.right,dy);
                if (j) link(i,j-1,dx); else face(bc.bottom,dx);
                if (j+1<ny) link(i,j+1,dx); else face(bc.top,dx);
                // The thermostat also removes heat generated in fixed half cells.
                if (fixed) {
                    const Real reaction=power-outward-surface;
                    surface+=reaction;
                    thermostat+=dt*std::abs(reaction);
                }
                before+=mass*t;
                after+=mass*u;
                supplied+=dt*power;
                released+=dt*surface;
                balance[group]+=mass*(u-t)+dt*(surface-power);
                record(node,mass*(u-t)+dt*(surface+outward-power));
            }
        }
        CHECK(std::abs(dt*(cut[0]+cut[1]))<1e-15L);
        for (int p : {0,1}) record(part,balance[p]+dt*cut[p]);
        if (!step) initial=before;
        input+=supplied;
        output+=released;
        record(global,after-before+released-supplied);
        record(cumulative,after-initial+output-input);
        if (implicit && !iterations) {
            if (!result.zero_steps) {
                result.first_zero=step+1;
                result.cumulative_at_first_zero=std::abs(after-initial+output-input);
            }
            ++result.zero_steps;
        }
    }
    CHECK(advance(batch,steps)==result.iterations);
    for (int p=0; p<nx*ny; ++p)
        CHECK(batch.current()[p]==f.current()[p] && batch.next()[p]==f.next()[p]);
    CHECK(cross>0 && (heat ? input>0 : input==0));
    result.peak=cumulative;
    result.within_budget=node<1e-12L && part<1e-12L && global<1e-12L && cumulative<1e-11L;
    if (std::holds_alternative<Dirichlet>(bc.left)) CHECK(thermostat>0);
    if (diagnostic) return result;
    CHECK(result.within_budget);
    std::cout << name << ',' << steps << ',' << dt << ',' << input << ',' << output << ','
              << cross << ',' << thermostat << ',' << node << ',' << part << ',' << global
              << ',' << cumulative << '\n';
    return result;
}
} // namespace

int main(int argc, char** argv)
{
    const Mixed dndr{Dirichlet{30},NormalGradient{-1},Dirichlet{30},Convection{25,5}};
    constexpr double strict=1e-15;
    std::cout << std::setprecision(17);
    if (argc==2 && std::string_view(argv[1])=="sensitivity") {
        std::cout << "rtol,iterations,first_zero_step,zero_steps,cumulative_at_first_zero,"
                     "max_cumulative,within_budget\n";
        for (double tol : {ImplicitOptions{}.relative_tolerance,5e-15,strict}) {
            const auto r=audit("DNDR",dndr,true,tol,Preconditioner::jacobi,true);
            std::cout << r.tolerance << ',' << r.iterations << ',' << r.first_zero << ','
                      << r.zero_steps << ',' << r.cumulative_at_first_zero << ',' << r.peak
                      << ',' << r.within_budget << '\n';
            if (tol==strict) CHECK(r.within_budget);
        }
        return 0;
    }
    CHECK(argc==1 || ((argc==2 || argc==3) && std::string_view(argv[1])=="implicit"));
    const std::string_view kind=argc==3 ? argv[2] : "jacobi";
    auto pc=Preconditioner::jacobi;
    if (kind=="none") pc=Preconditioner::none;
    else if (kind=="line-x") pc=Preconditioner::line_x;
    else if (kind=="line-y") pc=Preconditioner::line_y;
    else if (kind=="line-add") pc=Preconditioner::line_add;
    else if (kind=="line-xyx") pc=Preconditioner::line_xyx;
    else if (kind=="line-yxy") pc=Preconditioner::line_yxy;
    else if (kind=="block-xy") pc=Preconditioner::block_xy;
    else if (kind=="block-auto") pc=Preconditioner::block_auto;
    else if (kind=="block-var") pc=Preconditioner::block_var;
    else if (kind=="adaptive-v1") pc=Preconditioner::adaptive_v1;
    else if (kind=="adaptive") pc=Preconditioner::adaptive;
    else if (kind=="sweep-cost") pc=Preconditioner::sweep_cost;
    else if (kind=="sweep-geometry") pc=Preconditioner::sweep_geometry;
    else if (kind=="sweep-transient") pc=Preconditioner::sweep_transient;
    else CHECK(kind=="jacobi");
    const double tolerance=argc==1 ? 0 : strict;
    std::cout << "case,steps,dt,source_heat,external_heat,abs_interface,abs_thermostat,"
                 "max_node,max_region,max_step,max_cumulative\n";
    audit("insulated",{},false,tolerance,pc);
    audit("insulated_with_source",{},true,tolerance,pc);
    audit("NRRN",{NormalGradient{-2},Convection{5,0},Convection{2,10},NormalGradient{3}},true,tolerance,pc);
    audit("DRNR",{Dirichlet{40},Convection{2,0},NormalGradient{4},Convection{2,10}},true,tolerance,pc);
    audit("DNDR",dndr,true,tolerance,pc);
}
