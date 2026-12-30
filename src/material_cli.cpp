#include "heat2d/material.hpp"
#include "mixed_boundary_cli.hpp"
#ifdef HEAT2D_MATERIAL_MPI
#include "heat2d/mixed_mpi.hpp"
#include <mpi.h>
#elif defined(HEAT2D_MATERIAL_OMP)
#include "heat2d/material_omp.hpp"
#else
#include "heat2d/implicit.hpp"
#endif
#include <optional>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <limits>
#include <utility>

namespace {
using namespace heat2d;
constexpr std::string_view header="i,j,x,y,k,capacity,source,u";

struct Input {
    RectilinearGrid grid;
    MaterialMap properties;
    std::vector<double> temperature;
};

std::array<std::string_view,8> split(std::string_view line)
{
    std::array<std::string_view,8> columns;
    for (std::size_t c=0; c<columns.size(); ++c) {
        const auto end=line.find(',');
        if ((end==line.npos)!=(c+1==columns.size()) || line.empty() || end==0)
            throw std::invalid_argument("expected eight nonempty CSV fields");
        columns[c]=line.substr(0,end);
        if (end!=line.npos) line.remove_prefix(end+1);
    }
    return columns;
}

Input load(const char* path)
{
    std::ifstream file(path);
    if (!file) throw std::invalid_argument("cannot open material CSV");
    std::string line;
    auto read=[&]() {
        if (!std::getline(file,line)) return false;
        if (!line.empty() && line.back()=='\r') line.pop_back();
        return true;
    };
    if (!read() || line!=header) throw std::invalid_argument("expected i,j,x,y,k,capacity,source,u");
    std::vector<double> x,y,temperature;
    MaterialMap map;
    std::size_t width=0;
    while (read()) {
        const auto r=split(line);
        const auto i=parse<std::size_t>(r[0]), j=parse<std::size_t>(r[1]);
        const double xx=parse<double>(r[2]), yy=parse<double>(r[3]), u=parse<double>(r[7]);
        if (i==0) {
            if (j!=y.size() || width!=x.size())
                throw std::invalid_argument("expected consecutive complete rows starting at 0");
            y.push_back(yy);
            width=0;
        }
        if (y.empty() || j!=y.size()-1 || i!=width)
            throw std::invalid_argument("expected consecutive row-major node indices starting at 0,0");
        if (j==0) x.push_back(xx);
        if (i>=x.size() || x[i]!=xx || y.back()!=yy || !std::isfinite(u))
            throw std::invalid_argument("inconsistent coordinates or non-finite temperature");
        map.push_back({parse<double>(r[4]),parse<double>(r[5]),parse<double>(r[6])});
        temperature.push_back(u);
        ++width;
    }
    if (!file.eof() || width!=x.size()) throw std::invalid_argument("incomplete material CSV");
    return {{Axis(std::move(x)),Axis(std::move(y))},std::move(map),std::move(temperature)};
}

#ifdef HEAT2D_MATERIAL_MPI
// Only the axes are replicated. The root owns both full temperature layers,
// and MixedSlab distributes the nodal properties separately.
Axis share_axis(const Axis* root)
{
    int count=root ? root->size() : 0;
    MPI_Bcast(&count,1,MPI_INT,0,MPI_COMM_WORLD);
    std::vector<double> nodes(count);
    if (root) {
        for (int i=0; i<count; ++i) nodes[i]=root->node(i);
    }
    MPI_Bcast(nodes.data(),count,MPI_DOUBLE,0,MPI_COMM_WORLD);
    return Axis(std::move(nodes));
}
#endif

void write_csv(const Input& input, const Field& field)
{
    const auto& grid=input.grid;
    const auto& map=input.properties;
    std::cout << header << '\n';
    for (int j=0; j<field.rows(); ++j) {
        for (int i=0; i<field.cols(); ++i) {
            const auto& m=map[static_cast<std::size_t>(j)*field.cols()+i];
            std::cout << i << ',' << j << ',' << grid.x.node(i) << ',' << grid.y.node(j)
                      << ',' << m.conductivity << ',' << m.capacity << ',' << m.source
                      << ',' << field.at(i,j) << '\n';
        }
    }
}

int cli(int argc, char** argv, int rank)
{
    const std::string_view mode=argc>1 ? argv[1] : "";
    std::optional<Input> input;
    std::optional<Field> field;
    Mixed bc;
    int steps=0;
    double dt=0, limit=0;
#ifdef HEAT2D_MATERIAL_MPI
    auto policy=distributed::MaterialPolicy::base;
    bool immutable=false;
#endif
    bool failed=false;
    try {
#if defined(HEAT2D_MATERIAL_MPI) || defined(HEAT2D_MATERIAL_OMP)
        if (mode=="implicit")
            throw std::invalid_argument("implicit is serial only; use heat2d_material");
#ifdef HEAT2D_MATERIAL_MPI
        if (mode=="solve" && argc==10) {
            const std::string_view name=argv[9];
            using P=distributed::MaterialPolicy;
            if (name=="batch") policy=P::batch;
            else if (name=="compact") policy=P::compact;
            else if (name=="both") policy=P::both;
            else if (name=="wall") policy=P::wall;
            else if (name=="reuse") policy=P::reuse;
            else if (name=="wall-reuse") policy=P::wall_reuse;
            else if (name=="operator") immutable=true;
            else if (name!="base") throw std::invalid_argument("expected base, batch, compact, both, wall, reuse, wall-reuse or operator");
            --argc;
        }
#endif
        if (!((mode=="limit" && argc==7) || (mode=="solve" && argc==9)))
            throw std::invalid_argument("expected limit FILE L R B T | solve FILE steps dt L R B T");
#else
        if (!((mode=="limit" && argc==7) || (mode=="solve" && argc==9)
              || (mode=="implicit" && (argc==9 || argc==11 || argc==12))))
            throw std::invalid_argument("expected limit FILE L R B T | solve FILE steps dt L R B T | "
                                        "implicit FILE steps dt L R B T [rtol max_iterations [none|jacobi|line-x|line-y|line-add|line-xyx|line-yxy|block-xy|block-auto|block-var|adaptive|adaptive-v1|sweep-cost|sweep-geometry|sweep-transient]]");
#endif
        const int first=mode=="limit" ? 3 : 5;
        bc={parse_side(argv[first]),parse_side(argv[first+1]),
            parse_side(argv[first+2]),parse_side(argv[first+3])};
        if (mode!="limit") {
            steps=parse<int>(argv[3]);
            dt=parse<double>(argv[4]);
        }
        if (rank==0) {
            input.emplace(load(argv[2]));
            if (mode=="limit") {
                limit=material_dt_limit(input->grid,input->properties,bc);
            } else {
                field.emplace(input->grid.x.size(),input->grid.y.size());
                std::copy(input->temperature.begin(),input->temperature.end(),field->exchange_data());
            }
        }
    } catch (const std::exception& e) {
        if (rank==0) std::cerr << e.what() << '\n';
        failed=true;
    }
#ifdef HEAT2D_MATERIAL_MPI
    // No rank enters a variable-sized collective after a parse or I/O error.
    // Also reject inconsistent modes before a rank can leave on the limit path.
    int flags[]{failed, mode=="limit", mode=="solve"};
    MPI_Allreduce(MPI_IN_PLACE,flags,3,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if (flags[0] || (flags[1] && flags[2])) {
        if (rank==0 && !failed) std::cerr << "invalid or inconsistent MPI material arguments\n";
        return 1;
    }
#else
    if (failed) return 1;
#endif
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    if (mode=="limit") {
        if (rank==0) std::cout << limit << '\n';
        return 0;
    }
#ifdef HEAT2D_MATERIAL_MPI
    const RectilinearGrid grid{share_axis(input ? &input->grid.x : nullptr),
                               share_axis(input ? &input->grid.y : nullptr)};
    distributed::MixedSlab slab(grid.x.size(),grid.y.size());
    slab.scatter(field ? &*field : nullptr);
    const auto* map=input ? &input->properties : nullptr;
    if (immutable) {
        const auto op=slab.prepare_material(dt,grid,map,bc);
        slab.advance_material(steps,op);
    } else slab.advance_material(steps,dt,grid,map,bc,nullptr,policy);
    slab.gather(field ? &*field : nullptr);
#elif defined(HEAT2D_MATERIAL_OMP)
    advance_material_omp(*field,steps,dt,input->grid,input->properties,bc);
#else
    const auto& grid=input->grid;
    const auto& map=input->properties;
    if (mode=="implicit") {
        ImplicitOptions options;
        if (argc>=11) options={parse<double>(argv[9]),parse<int>(argv[10])};
        if (argc==12) {
            const std::string_view pc=argv[11];
            if (pc=="none") options.preconditioner=Preconditioner::none;
            else if (pc=="line-x") options.preconditioner=Preconditioner::line_x;
            else if (pc=="line-y") options.preconditioner=Preconditioner::line_y;
            else if (pc=="line-add") options.preconditioner=Preconditioner::line_add;
            else if (pc=="line-xyx") options.preconditioner=Preconditioner::line_xyx;
            else if (pc=="line-yxy") options.preconditioner=Preconditioner::line_yxy;
            else if (pc=="block-xy") options.preconditioner=Preconditioner::block_xy;
            else if (pc=="block-auto") options.preconditioner=Preconditioner::block_auto;
            else if (pc=="block-var") options.preconditioner=Preconditioner::block_var;
            else if (pc=="adaptive") options.preconditioner=Preconditioner::adaptive;
            else if (pc=="sweep-geometry") options.preconditioner=Preconditioner::sweep_geometry;
            else if (pc=="sweep-transient") options.preconditioner=Preconditioner::sweep_transient;
            else if (pc=="sweep-cost") options.preconditioner=Preconditioner::sweep_cost;
            else if (pc=="adaptive-v1") options.preconditioner=Preconditioner::adaptive_v1;
            else if (pc!="jacobi") throw std::invalid_argument("invalid implicit preconditioner");
        }
        const auto report=advance_implicit(*field,steps,dt,grid,map,bc,options);
        std::cerr << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "unknowns=" << report.unknowns << " nnz=" << report.nonzeros
                  << " iterations=" << report.iterations << " max_iterations=" << report.max_iterations
                  << " max_relative_residual=" << report.max_relative_residual << '\n';
    } else {
        advance_material(*field,steps,dt,grid,map,bc);
    }
#endif
    if (rank==0) write_csv(*input,*field);
    return 0;
}
} // namespace

int main(int argc, char** argv)
{
    int rank=0, status=1;
#ifdef HEAT2D_MATERIAL_MPI
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
#endif
    try {
        status=cli(argc,argv,rank);
    } catch (const std::invalid_argument& e) {
        if (rank==0) std::cerr << e.what() << '\n';
    } catch (const std::overflow_error& e) {
        if (rank==0) std::cerr << e.what() << '\n';
    } catch (const std::exception& e) {
        if (rank==0) std::cerr << e.what() << '\n';
#ifdef HEAT2D_MATERIAL_MPI
        // Unanticipated local failures may strand peers in a collective.
        MPI_Abort(MPI_COMM_WORLD,1);
#endif
        return 1;
    }
#ifdef HEAT2D_MATERIAL_MPI
    MPI_Finalize();
#endif
    return status;
}
