#include "check.hpp"
#include "../src/implicit_system.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

namespace {
using namespace heat2d;
const RectilinearGrid unit{Axis({0,1,2}),Axis({0,1,2})};

void matrix()
{
    const RectilinearGrid g{Axis({0,.04,.31,.8,1}),Axis({0,.12,.27,1})};
    MaterialMap material;
    for (int i=0; i<20; ++i) material.push_back({i%5<2 ? 1. : 1000.,.5+i,-3.});
    const Mixed bc{Dirichlet{30},Convection{4,18},NormalGradient{2},NormalGradient{}};
    const auto a=detail::assemble_implicit(g,material,bc,.05);
    CHECK(a.nodes.size()==16 && a.fixed.size()==4 && a.values.size()==64);
    CHECK(a.offsets.size()==17 && a.offsets.front()==0 && a.offsets.back()==a.values.size());
    for (std::size_t i=0; i<a.nodes.size(); ++i) {
        long double sum=0;
        bool diagonal=false;
        for (auto t=a.offsets[i]; t<a.offsets[i+1]; ++t) {
            const auto j=a.columns[t];
            CHECK(j<a.nodes.size() && (t==a.offsets[i] || a.columns[t-1]<j));
            if (j==i) {
                CHECK(a.values[t]==a.diagonal[i] && a.mass[i]>0);
                diagonal=true;
            } else {
                CHECK(a.values[t]<0);
                bool paired=false;
                for (auto q=a.offsets[j]; q<a.offsets[j+1]; ++q)
                    if (a.columns[q]==i && a.values[q]==a.values[t]) paired=true;
                CHECK(paired);
            }
            sum+=a.values[t];
        }
        CHECK(diagonal && sum>0);
    }
}

void hand_step()
{
    const Mixed bc{Dirichlet{0},Dirichlet{0},Dirichlet{0},Dirichlet{0}};
    MaterialMap mat(9,{1,1,2});
    Field f(3,3);
    std::fill_n(f.exchange_data(),9,7.);
    std::fill_n(f.next(),9,-1.);
    f.set_inside(1,1,1.);
    const auto zero=advance_implicit(f,0,2,unit,mat,bc);
    CHECK(zero.iterations==0 && zero.unknowns==1 && zero.nonzeros==1);
    CHECK(f.current()[0]==0 && f.current()[4]==1 && f.next()[0]==-1);
    // Only one unknown. dt=2 is eight times the explicit stability bound.
    CHECK(material_dt_limit(unit,mat,bc)==.25);
    const auto report=advance_implicit(f,1,2,unit,mat,bc);
    CHECK(report.iterations==1 && report.max_relative_residual<1e-14);
    CHECK(std::abs(f.current()[4]-5./9)<1e-15 && f.next()[4]==1);
    CHECK(f.at(0,0)==0 && f.next()[0]==0);
    // An insulated constant state is already a solution, even for a large step.
    std::fill_n(f.exchange_data(),9,10.);
    mat.assign(9,{1,1,0});
    CHECK(advance_implicit(f,4,100,unit,mat,{}).iterations==0);
    for (int i=0; i<9; ++i) CHECK(f.current()[i]==10 && f.next()[i]==10);
    // Uniform heating has an exact linear-in-time solution for either scheme.
    mat.assign(9,{1,4,8});
    advance_implicit(f,5,2,unit,mat,{});
    for (int i=0; i<9; ++i) {
        CHECK(std::abs(f.current()[i]-30)<1e-12);
        CHECK(std::abs(f.next()[i]-26)<1e-12);
    }
}

void weak_heating()
{
    // Each increment is smaller than rtol times the initial temperature,
    // but well above one ULP. Iteration zero must not freeze the field.
    Field f(3,3);
    std::fill_n(f.exchange_data(),9,1.);
    constexpr double q=0x1p-42;
    const auto report=advance_implicit(f,16,1,unit,MaterialMap(9,{1,1,q}),{});
    CHECK(report.iterations==16);
    for (int i=0; i<9; ++i) {
        CHECK(f.current()[i]==1+16*q);
        CHECK(f.next()[i]==1+15*q);
    }
}

void preconditioners()
{
    const RectilinearGrid g{Axis({0,.04,.31,.8,1}),Axis({0,.12,.27,1})};
    const Mixed bc{Dirichlet{30},Convection{4,18},NormalGradient{2},NormalGradient{}};
    MaterialMap mat;
    Field initial(5,4);
    for (int i=0; i<20; ++i) {
        mat.push_back({i%5<2 ? .5 : 8.,.5+i,-3.});
        initial.exchange_data()[i]=20+i%7;
    }
    auto reference=initial;
    const auto baseline=advance_implicit(reference,7,.05,g,mat,bc);
    for (auto kind : {Preconditioner::none,Preconditioner::jacobi,
                      Preconditioner::line_x,Preconditioner::line_y,
                      Preconditioner::line_add,Preconditioner::line_xyx,
                      Preconditioner::line_yxy,Preconditioner::block_xy,Preconditioner::block_auto,
                      Preconditioner::block_var}) {
        int recorded=-1;
        const AdvanceProbe probe{
            &recorded,
            [](void* context) {
                auto& count=*static_cast<int*>(context);
                CHECK(count==-1);
                count=0;
            },
            [](void* context,const Field& f,int step) {
                auto& count=*static_cast<int*>(context);
                CHECK(count+1==step && f.current()[0]==30 && f.next()[0]==30);
                count=step;
            }};
        auto f=initial;
        std::vector<ImplicitStep> history{{-1,-1}};
        const ImplicitOptions options{1e-12,2000,kind,&probe,&history};
        const auto report=advance_implicit(f,7,.05,g,mat,bc,options);
        CHECK(recorded==7 && report.max_relative_residual<=1e-12 && history.size()==7);
        long long total=0;
        int peak=0;
        double worst=0;
        for (const auto& step : history) {
            CHECK(step.iterations>0 && step.relative_residual>=0 && step.relative_residual<=1e-12);
            total+=step.iterations;
            peak=std::max(peak,step.iterations);
            worst=std::max(worst,step.relative_residual);
        }
        CHECK(total==report.iterations && peak==report.max_iterations && worst==report.max_relative_residual);
        for (int i=0; i<20; ++i) {
            CHECK(std::abs(f.current()[i]-reference.current()[i])<2e-9);
            CHECK(std::abs(f.next()[i]-reference.next()[i])<2e-9);
        }
        if (kind==Preconditioner::jacobi) {
            CHECK(report.iterations==baseline.iterations);
            CHECK(std::equal(f.current(),f.current()+20,reference.current()));
        }
    }

    // One free horizontal line: the block is the exact matrix.
    const RectilinearGrid strip{g.x,unit.y};
    const Mixed horizontal{NormalGradient{2},Convection{4,18},Dirichlet{30},Dirichlet{10}};
    Field line(5,3);
    mat.resize(15);
    const auto exact=advance_implicit(line,3,.01,strip,mat,horizontal,
                                      {1e-12,1,Preconditioner::line_x});
    CHECK(exact.iterations==3 && exact.max_relative_residual<=1e-12);
    // A single free row has no vertical edges. Its y blocks are singletons.
    Field singleton(5,3), diagonal(5,3);
    const auto y=advance_implicit(singleton,3,.01,strip,mat,horizontal,{1e-12,20,Preconditioner::line_y});
    const auto d=advance_implicit(diagonal,3,.01,strip,mat,horizontal);
    CHECK(y.iterations==d.iterations && y.max_iterations>1);
    CHECK(std::equal(singleton.current(),singleton.current()+15,diagonal.current()));

    // One free vertical line: consecutive indices must form singleton blocks.
    const RectilinearGrid column{unit.x,g.y};
    const Mixed vertical{Dirichlet{30},Dirichlet{10},{},{}};
    Field by_line(3,4), by_diag(3,4);
    mat.resize(12);
    const auto a=advance_implicit(by_line,3,.01,column,mat,vertical,
                                  {1e-12,20,Preconditioner::line_x});
    const auto b=advance_implicit(by_diag,3,.01,column,mat,vertical);
    CHECK(a.iterations==b.iterations && a.max_iterations>1);
    CHECK(std::equal(by_line.current(),by_line.current()+12,by_diag.current()));
    // The same column forms one exact y block, despite its physical stride of 3.
    Field single(3,4);
    const auto v=advance_implicit(single,3,.01,column,mat,vertical,{1e-12,1,Preconditioner::line_y});
    CHECK(v.iterations==3 && v.max_iterations==1 && v.max_relative_residual<=1e-12);
    for (int p=0; p<12; ++p) CHECK(std::abs(single.current()[p]-by_diag.current()[p])<1e-10);
}

void transposed_lines()
{
    // The corner shared by two fixed walls is projected only once. The
    // transposed free rectangle has a different stride from the physical grid.
    const RectilinearGrid g{Axis({0,.003,.26,.41,.83,1}),Axis({0,.11,.3,1.2})};
    const RectilinearGrid gt{g.y,g.x};
    const Mixed bc{Dirichlet{30},NormalGradient{-2},Dirichlet{30},Convection{4,18}};
    const Mixed bct{bc.bottom,bc.top,bc.left,bc.right};
    const int nx=g.x.size(), ny=g.y.size();
    MaterialMap m(nx*ny), mt(nx*ny);
    Field x(nx,ny), y(ny,nx);
    for (int j=0; j<ny; ++j)
        for (int i=0; i<nx; ++i) {
            const int p=j*nx+i, q=i*ny+j;
            m[p]=mt[q]={i>=2 && j>=2 ? 4. : .5,1.+i+.2*j,2.*j-i};
            x.exchange_data()[p]=y.exchange_data()[q]=25+2*i-j;
        }
    const auto a=advance_implicit(x,5,.017,g,m,bc,{1e-13,100,Preconditioner::line_x});
    const auto b=advance_implicit(y,5,.017,gt,mt,bct,{1e-13,100,Preconditioner::line_y});
    CHECK(a.unknowns==15 && a.unknowns==b.unknowns && a.nonzeros==b.nonzeros);
    CHECK(a.max_relative_residual<=1e-13 && b.max_relative_residual<=1e-13);
    for (int j=0; j<ny; ++j)
        for (int i=0; i<nx; ++i) {
            const int p=j*nx+i, q=i*ny+j;
            CHECK(std::abs(x.current()[p]-y.current()[q])<1e-10);
            CHECK(std::abs(x.next()[p]-y.next()[q])<1e-10);
        }
}

void failures()
{
    Field f(3,3);
    f.set_inside(1,1,12);
    std::fill_n(f.next(),9,-2.);
    const auto saved=f;
    MaterialMap m(9,{1,1,0});
    auto unchanged=[&]() {
        CHECK(std::equal(f.current(),f.current()+9,saved.current()));
        CHECK(std::equal(f.next(),f.next()+9,saved.next()));
    };
    const auto reject=[&](double dt, ImplicitOptions opts, Mixed bc=Mixed{}) {
        must_throw<std::invalid_argument>([&]{advance_implicit(f,1,dt,unit,m,bc,opts);});
        unchanged();
    };
    reject(-1,{});
    reject(0,{});
    reject(std::numeric_limits<double>::infinity(),{});
    reject(.25,{0,4});
    reject(.25,{1,4});
    reject(.25,{1e-12,0});
    reject(.25,{1e-12,4,static_cast<Preconditioner>(-1)});
    reject(.25,{},Mixed{Dirichlet{10},{},Dirichlet{1},{}});
    reject(.25,{},Mixed{Convection{-1,0},{},{},{}});
    m[8].capacity=0;
    reject(.25,{});
    m[8].capacity=1;
    std::vector<ImplicitStep> history{{-1,-1}};
    for (auto kind : {Preconditioner::line_y,Preconditioner::line_add,Preconditioner::line_xyx,
                      Preconditioner::line_yxy,Preconditioner::block_xy,Preconditioner::block_auto}) {
        const ImplicitOptions opts{1e-12,1,kind,nullptr,&history};
        advance_implicit(f,0,1,unit,m,{},opts);
        CHECK(history.empty());
        history.push_back({-1,-1});
        must_throw<std::runtime_error>([&]{advance_implicit(f,2,1,unit,m,{},opts);});
        CHECK(history.empty());
        unchanged();
    }
    must_throw<std::runtime_error>([&]{
        advance_implicit(f,2,1,unit,m,{Dirichlet{20},{},{},{}},{1e-12,1});
    });
    unchanged();
    // A single 3x3 tile is the entire free system. A one-iteration limit
    // must succeed here and must fail on the multi-tile problem below.
    const ImplicitOptions once{1e-12,1,Preconditioner::block_var,nullptr,&history};
    auto exact=f;
    const auto direct=advance_implicit(exact,1,1,unit,m,{},once);
    CHECK(direct.iterations==1 && direct.max_relative_residual<=1e-12);
    const RectilinearGrid wide{Axis({0,.25,.5,1}),Axis({0,.5,1})};
    Field two(4,3);
    two.set_inside(1,1,12);
    std::fill_n(two.next(),12,-2.);
    const auto before=two;
    must_throw<std::runtime_error>([&]{
        advance_implicit(two,2,1,wide,MaterialMap(12,{1,1,0}),{},once);
    });
    CHECK(history.empty());
    CHECK(std::equal(two.current(),two.current()+12,before.current()));
    CHECK(std::equal(two.next(),two.next()+12,before.next()));
    // A nonzero storage term below the double range is not a zero RHS.
    Field tiny(3,3);
    std::fill_n(tiny.exchange_data(),9,1e-150);
    std::fill_n(tiny.next(),9,-1.);
    must_throw<std::overflow_error>([&]{
        advance_implicit(tiny,1,1,unit,MaterialMap(9,{1e-200,1e-200,0}),{});
    });
    for (int i=0; i<9; ++i) CHECK(tiny.current()[i]==1e-150 && tiny.next()[i]==-1.);
    const auto report=advance_implicit(f,2,1,unit,m,{});
    CHECK(report.iterations>1 && report.max_relative_residual<=1e-12);
    for (int i=0; i<9; ++i) CHECK(f.current()[i]>=0 && f.current()[i]<=12);
}
} // namespace

int main()
{
    matrix();
    hand_step();
    weak_heating();
    preconditioners();
    transposed_lines();
    failures();
    std::cout << "CSR symmetry, hand steps, warm starts, preconditioners and failure guards passed\n";
}
