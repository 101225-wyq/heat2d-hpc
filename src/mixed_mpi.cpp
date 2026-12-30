#include "mixed_slab.hpp"
#include "material_cache.hpp"
#include "nonuniform_step.hpp"
#include "mpi_domain.hpp"
#include <algorithm>
#include <array>
#include <limits>
#include <type_traits>

namespace heat2d::distributed {
namespace {
// A different step count could strand a neighbor inside Sendrecv.
// Check agreement once per advance, never inside the time loop.
template<std::size_t N>
void agree(const std::array<double,N>& values)
{
    auto root = values;
    MPI_Bcast(root.data(),N,MPI_DOUBLE,0,MPI_COMM_WORLD);
    int mismatch = values!=root;
    MPI_Allreduce(MPI_IN_PLACE,&mismatch,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if (mismatch) throw std::invalid_argument("inconsistent or non-finite mixed MPI parameters");
}

World checked_world(int cols, int rows)
{
    World w{};
    MPI_Comm_rank(MPI_COMM_WORLD,&w.rank);
    MPI_Comm_size(MPI_COMM_WORLD,&w.size);
    agree<2>({double(cols),double(rows)});
    if (cols<3 || rows<3 || cols>std::numeric_limits<int>::max()/rows)
        throw std::invalid_argument("invalid grid or MPI count overflow");
    if (w.size>rows)
        throw std::invalid_argument("more MPI ranks than physical rows");
    return w;
}

void check_args(int steps, double alpha, double k, double dt, double geometry_x, double geometry_y,
                const Mixed& bc, int threads, int mode, int poll_rows, bool compact_walls)
{
    std::array<double,22> args{double(steps),alpha,k,dt,geometry_x,geometry_y};
    int i = 6;
    for (const auto* face : {&bc.left,&bc.right,&bc.bottom,&bc.top}) {
        args[i] = static_cast<double>(face->index());
        if (auto d=std::get_if<Dirichlet>(face)) args[i+1] = d->temperature;
        else if (auto n=std::get_if<NormalGradient>(face)) args[i+1] = n->g;
        else {
            const auto r = std::get<Convection>(*face);
            args[i+1] = r.h;
            args[i+2] = r.ambient;
        }
        i += 3;
    }
    args[i++] = threads;
    args[i++] = mode;
    args[i++] = poll_rows;
    args[i] = compact_walls;
    agree(args);
}
} // namespace

struct MixedSlab::Impl {
    World w;
    Partition part;
    int cols, rows, first;
    Field local;
    bool ready = false;

    Impl(int width, int height)
        : w(checked_world(width,height)), part(w,width,height,RowSet::all),
          cols(width), rows(height), first(part.offsets[w.rank]/width),
          local(width,part.owned+2) {}

    void check_root(const Field* f) const
    {
        int valid = w.rank==0 && f && f->cols()==cols && f->rows()==rows;
        MPI_Bcast(&valid,1,MPI_INT,0,MPI_COMM_WORLD);
        if (!valid) throw std::invalid_argument("invalid global mixed field on rank 0");
    }
};

MixedSlab::MixedSlab(int cols, int rows) : impl_(std::make_unique<Impl>(cols,rows)) {}
MixedSlab::~MixedSlab() = default;

void MixedSlab::scatter(const Field* root)
{
    auto& s = *impl_;
    s.check_root(root);
    distributed::scatter(s.w,s.part,root,s.local);
    MPI_Scatterv(s.w.rank==0 ? root->next() : nullptr,s.part.counts.data(),
                 s.part.offsets.data(),MPI_DOUBLE,s.local.next()+s.cols,
                 s.part.counts[s.w.rank],MPI_DOUBLE,0,MPI_COMM_WORLD);
    s.ready = true;
}

SlabUpdate SlabAccess::prepare(MixedSlab& slab, int steps, double alpha, double k, double dt,
                               double dx, double dy, const Mixed& bc, int threads, int mode, int poll_rows,
                               bool compact_walls)
{
    auto& s = *slab.impl_;
    if (!s.ready) throw std::logic_error("scatter before advancing a mixed slab");
    check_args(steps,alpha,k,dt,dx,dy,bc,threads,mode,poll_rows,compact_walls);
    return {s.local,s.part,s.first,s.cols,s.rows,s.w.size,
            detail::mixed_step(steps,alpha,k,dt,dx,dy,bc)};
}

void MixedSlab::advance(int steps, double alpha, double k, double dt,
                        double dx, double dy, Mixed bc)
{
    const auto s = SlabAccess::prepare(*this,steps,alpha,k,dt,dx,dy,bc,0);
    s.kernel.project(s.local.exchange_data()+s.cols,s.cols,s.first,s.part.owned,s.rows);
    for (int step=0; step<steps; ++step) {
        // Exchange whole OLD rows, including both side walls. At a physical
        // end MPI_PROC_NULL leaves an unused receive buffer.
        exchange(s.local,s.part);
        for (int j=0; j<s.part.owned; ++j) {
            const auto offset = static_cast<std::size_t>(j+1)*s.cols;
            s.kernel.row(s.local.current()+offset,s.local.next()+offset,s.cols,s.first+j,s.rows);
        }
        s.local.swap_buffers();
    }
}

NonuniformRows SlabAccess::prepared(MixedSlab& slab, int steps, int cols, int rows, std::uint64_t id)
{
    auto& s=*slab.impl_;
    // Match the first collective of check_args, including when a peer
    // mistakenly selects the ordinary material path. Two exact 32-bit
    // pieces retain every bit of the assembly identifier in a double array.
    check_args(steps,double(id>>32),double(std::uint32_t(id)),double(s.ready),
               s.cols,s.rows,{},0,-11,0,false);
    if (!s.ready) throw std::logic_error("scatter before advancing a mixed slab");
    if (steps<0 || s.cols!=cols || s.rows!=rows)
        throw std::invalid_argument("invalid step count or material operator dimensions");
    return {s.local,s.part,s.first,s.cols,s.rows,s.w.size};
}

NonuniformRows SlabAccess::nonuniform(MixedSlab& slab, int steps, double alpha, double k, double dt,
                                        const RectilinearGrid& grid, const Mixed& bc, int threads, int mode)
{
    auto& s=*slab.impl_;
    if (!s.ready) throw std::logic_error("scatter before advancing a mixed slab");
    // Agree on lengths before any variable-sized collective. A matching
    // length alone does not guarantee the same flux across an interface.
    check_args(steps,alpha,k,dt,grid.x.size(),grid.y.size(),bc,threads,mode,0,false);
    if (grid.x.size()!=s.cols || grid.y.size()!=s.rows)
        throw std::invalid_argument("field and grid dimensions differ");
    std::vector<double> coordinates(s.cols+s.rows);
    if (s.w.rank==0) {
        for (int i=0; i<s.cols; ++i) coordinates[i]=grid.x.node(i);
        for (int j=0; j<s.rows; ++j) coordinates[s.cols+j]=grid.y.node(j);
    }
    MPI_Bcast(coordinates.data(),s.cols+s.rows,MPI_DOUBLE,0,MPI_COMM_WORLD);
    int mismatch=0;
    for (int i=0; i<s.cols; ++i) mismatch|=coordinates[i]!=grid.x.node(i);
    for (int j=0; j<s.rows; ++j) mismatch|=coordinates[s.cols+j]!=grid.y.node(j);
    MPI_Allreduce(MPI_IN_PLACE,&mismatch,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if (mismatch) throw std::invalid_argument("inconsistent nonuniform MPI coordinates");
    return {s.local,s.part,s.first,s.cols,s.rows,s.w.size};
}

void MixedSlab::advance_nonuniform(int steps, double alpha, double k, double dt,
                                    const RectilinearGrid& grid, const Mixed& bc,
                                    NonuniformProfile* profile)
{
    const double begin=profile ? MPI_Wtime() : 0;
    const auto s=SlabAccess::nonuniform(*this,steps,alpha,k,dt,grid,bc,0,-1);
    const double ready=profile ? MPI_Wtime() : 0;
    const detail::NonuniformStep kernel(s.cols,s.rows,steps,alpha,k,dt,grid,bc);
    kernel.project(s.local.exchange_data()+s.cols,s.first,s.part.owned);
    if (profile) {
        *profile={};
        profile->wait=ready-begin;
        profile->setup=MPI_Wtime()-ready;
    }

    auto run=[&](auto measure) {
        constexpr bool trace=decltype(measure)::value;
        // The no-probe specialization makes no per-step clock calls.
        auto step=[&]() {
            double start=0, received=0;
            if constexpr (trace) start=MPI_Wtime();
            exchange(s.local,s.part);
            if constexpr (trace) received=MPI_Wtime();
            bool ok=true;
            for (int j=0; j<s.part.owned; ++j) {
                const auto offset=static_cast<std::size_t>(j+1)*s.cols;
                if (!kernel.row(s.local.current()+offset,s.local.next()+offset,s.first+j))
                    ok=false;
            }
            if constexpr (trace) {
                profile->compute+=MPI_Wtime()-received;
                profile->halo+=received-start;
            }
            return ok;
        };
#ifdef HEAT2D_NONUNIFORM_BATCH
        constexpr int span=96;
        const auto count=static_cast<std::size_t>(s.part.owned)*s.cols;
        std::vector<double> saved;
#else
        constexpr int span=1;
#endif
        for (int done=0; done<steps; ) {
            const int length=std::min(span,steps-done);
            double start=0;
#ifdef HEAT2D_NONUNIFORM_BATCH
            if (length>1) {
                if constexpr (trace) start=MPI_Wtime();
                const auto* owned=s.local.current()+s.cols;
                saved.assign(owned,owned+count);
                if constexpr (trace) profile->checkpoint+=MPI_Wtime()-start;
            }
#endif
            // All ranks exchange the same number of rows, even if a local
            // failure has already occurred. Only the first failure matters.
            int first=length;
            for (int t=0; t<length; ++t) {
                if (!step()) first=std::min(first,t);
                if (length>1) s.local.swap_buffers();
            }
            if constexpr (trace) start=MPI_Wtime();
            MPI_Allreduce(MPI_IN_PLACE,&first,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
            if constexpr (trace) profile->reduce+=MPI_Wtime()-start;
            if (first<length) {
#ifdef HEAT2D_NONUNIFORM_BATCH
                if (length>1) {
                    // Restore the exact last successful layer on ALL ranks.
                    // Ghost rows are refreshed by exchange before each read.
                    if (length%2) s.local.swap_buffers();
                    std::copy(saved.begin(),saved.end(),s.local.exchange_data()+s.cols);
                    for (int t=0; t<first; ++t) {
                        step();
                        s.local.swap_buffers();
                    }
                }
#endif
                throw std::overflow_error("non-finite or out-of-range temperature");
            }
            if (length==1) s.local.swap_buffers();
            done+=length;
        }
    };
    if (profile) run(std::true_type{});
    else run(std::false_type{});
}

void MixedSlab::gather(Field* root) const
{
    auto& s = *impl_;
    if (!s.ready) throw std::logic_error("scatter before gathering a mixed slab");
    s.check_root(root);
    distributed::gather(s.w,s.part,s.local,root);
    MPI_Gatherv(s.local.next()+s.cols,s.part.counts[s.w.rank],MPI_DOUBLE,
                s.w.rank==0 ? root->next() : nullptr,s.part.counts.data(),
                s.part.offsets.data(),MPI_DOUBLE,0,MPI_COMM_WORLD);
}
} // namespace heat2d::distributed
