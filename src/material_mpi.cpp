#include "mixed_slab.hpp"
#include "material_cache.hpp"
#include <cstring>
#include <ctime>
#include <limits>
#include "mpi_domain.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <new>
#include <type_traits>

namespace heat2d::distributed {
namespace {
std::int64_t stamp()
{
    using namespace std::chrono;
    return duration_cast<nanoseconds>(steady_clock::now().time_since_epoch()).count();
}

double seconds(std::int64_t ns) { return ns*1e-9; }

// No rank projects or enters the next exchange when a peer rejects input.
template<class F>
void checked_stage(F prepare)
{
    int code=0;
    try { prepare(); }
    catch (const std::invalid_argument&) { code=1; }
    catch (const std::bad_alloc&) { code=2; }
    catch (const std::exception&) { code=3; }
    MPI_Allreduce(MPI_IN_PLACE,&code,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if (code==1) throw std::invalid_argument("invalid material map, coefficient or time step on an MPI rank");
    if (code==2) throw std::bad_alloc();
    if (code) throw std::runtime_error("material setup failed on an MPI rank");
}

// MPI counts refer to nodes, not doubles. Only k crosses the two ghost faces.
// C and Q are used only by the owner of a physical control volume.
void distribute(const NonuniformRows& s, const MaterialMap* root, MaterialMap& local, int rank)
{
    static_assert(std::is_standard_layout_v<Material> && sizeof(Material)==3*sizeof(double));
    MPI_Datatype node;
    MPI_Type_contiguous(3,MPI_DOUBLE,&node);
    MPI_Type_commit(&node);
    auto* first=local.data()+s.cols;
    MPI_Scatterv(rank==0 ? root->data() : nullptr,s.part.counts.data(),s.part.offsets.data(),node,
                 first,s.part.counts[rank],node,0,MPI_COMM_WORLD);
    MPI_Type_free(&node);
    checked_stage([&]{ detail::validate_nodes(first,s.part.counts[rank]); });

    MPI_Datatype conductivities;
    MPI_Type_vector(s.cols,1,3,MPI_DOUBLE,&conductivities);
    MPI_Type_commit(&conductivities);
    auto* last=local.data()+static_cast<std::size_t>(s.part.owned)*s.cols;
    MPI_Sendrecv(&first->conductivity,1,conductivities,s.part.up,2,
                 &(last+s.cols)->conductivity,1,conductivities,s.part.down,2,
                 MPI_COMM_WORLD,MPI_STATUS_IGNORE);
    MPI_Sendrecv(&last->conductivity,1,conductivities,s.part.down,3,
                 &local.front().conductivity,1,conductivities,s.part.up,3,
                 MPI_COMM_WORLD,MPI_STATUS_IGNORE);
    MPI_Type_free(&conductivities);
}
// Preserve signed zero in the key without comparing padding in a variant.
bool same(double a, double b)
{
    return std::memcmp(&a,&b,sizeof(double))==0;
}

bool same(const Boundary& a, const Boundary& b)
{
    if (a.index()!=b.index()) return false;
    if (const auto* d=std::get_if<Dirichlet>(&a))
        return same(d->temperature,std::get<Dirichlet>(b).temperature);
    if (const auto* n=std::get_if<NormalGradient>(&a))
        return same(n->g,std::get<NormalGradient>(b).g);
    const auto& x=std::get<Convection>(a);
    const auto& y=std::get<Convection>(b);
    return same(x.h,y.h) && same(x.ambient,y.ambient);
}

bool same(const Axis& a, const Axis& b)
{
    if (a.size()!=b.size()) return false;
    for (int i=0; i<a.size(); ++i)
        if (!same(a.node(i),b.node(i))) return false;
    return true;
}

double cpu_seconds()
{
#ifdef CLOCK_THREAD_CPUTIME_ID
    timespec t{};
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t)==0) return t.tv_sec+t.tv_nsec*1e-9;
#endif
    return std::numeric_limits<double>::quiet_NaN();
}
// Preserve the same distribution, stability tests and row arithmetic
// regardless of who owns the resulting coefficients.
template<class Allocate>
void assemble(const NonuniformRows& s, int rank, const MaterialMap* root, const RectilinearGrid& grid,
              const Mixed& bc, double dt, bool compact, bool wall,
              std::vector<detail::MaterialRow>& rows, Allocate allocate)
{
    const auto width=static_cast<std::size_t>(s.cols);
    MaterialMap local;
    checked_stage([&] {
        if (!rank && (!root || root->size()!=width*s.rows))
            throw std::invalid_argument("missing or invalid root material map");
        local.resize(width*s.local.rows());
        rows.resize(s.part.owned);
        allocate();
    });
    distribute(s,root,local,rank);
    checked_stage([&] {
        for (int j=0; j<s.part.owned; ++j)
            rows[j].prepare(grid,bc,s.first+j,local.data()+(j+1)*width,dt,compact,wall);
    });
}

void apply_rows(const NonuniformRows& s, const std::vector<detail::MaterialRow>& rows, int steps,
                bool batch, std::vector<double>& saved, NonuniformProfile* profile, MaterialTrace* trace,
                MaterialDiagnostics* diagnostics, double start, double agreed)
{
    for (int j=0; j<s.part.owned; ++j)
        rows[j].project(s.local.exchange_data()+static_cast<std::size_t>(j+1)*s.cols);
    if (profile) {
        *profile={};
        profile->wait=agreed-start;
        profile->setup=MPI_Wtime()-agreed;
    }
    // Every rank communicates through the end of a batch, even on a
    // local failure. Only the prefix preceding the FIRST failure is valid.
    auto advance=[&](auto measure) {
        constexpr bool timing=decltype(measure)::value;
        auto update=[&]() {
            bool ok=true;
            auto row=[&](int j) {
                const auto offset=static_cast<std::size_t>(j+1)*s.cols;
                if (!rows[j].update(s.local.current()+offset,s.local.next()+offset)) ok=false;
            };
            if constexpr (timing) {
                if (diagnostics) {
                    const int first=s.first==0 ? 1 : 0;
                    const int end=s.part.owned-(s.first+s.part.owned==s.rows ? 1 : 0);
                    auto physical=[&](int j) {
                        const auto start_row=stamp();
                        row(j);
                        diagnostics->boundary+=seconds(stamp()-start_row);
                    };
                    const double before=cpu_seconds();
                    if (first) physical(0);
                    for (int j=first; j<end; ++j) row(j);
                    if (end<s.part.owned) physical(end);
                    diagnostics->cpu+=cpu_seconds()-before;
                    return ok;
                }
            }
            for (int j=0; j<s.part.owned; ++j) row(j);
            return ok;
        };
        for (int done=0; done<steps; ) {
            const int count=std::min(batch ? 8 : 1,steps-done);
            if (count>1) {
                const auto before=timing ? stamp() : 0;
                std::copy_n(s.local.current()+s.cols,saved.size(),saved.data());
                if constexpr (timing) if (profile) profile->checkpoint+=seconds(stamp()-before);
            }
            int first=count;
            for (int t=0; t<count; ++t) {
                const auto begin=timing ? stamp() : 0;
                exchange(s.local,s.part);
                const auto ready=timing ? stamp() : 0;
                if (!update()) first=std::min(first,t);
                const auto computed=timing ? stamp() : 0;
                const bool check=t+1==count;
                if (check) {
                    if (count==1) {
                        int failed=first==0;
                        MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
                        first=failed ? 0 : 1;
                    } else {
                        MPI_Allreduce(MPI_IN_PLACE,&first,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
                    }
                }
                if constexpr (timing) {
                    const auto end=check ? stamp() : computed;
                    if (profile) {
                        profile->halo+=seconds(ready-begin);
                        profile->compute+=seconds(computed-ready);
                        profile->reduce+=seconds(end-computed);
                    }
                    if (trace) (*trace)[done+t]={begin,ready,computed,end};
                }
                if (count>1 || first==count) s.local.swap_buffers();
            }
            if (first<count) {
                if (count>1) {
                    // Restore parity as well as the layer contents. The next
                    // exchange fills all ghost values used by the replay.
                    if (count%2) s.local.swap_buffers();
                    std::copy(saved.begin(),saved.end(),s.local.exchange_data()+s.cols);
                    for (int t=0; t<first; ++t) {
                        exchange(s.local,s.part);
                        update();
                        s.local.swap_buffers();
                    }
                }
                throw std::overflow_error("non-finite or out-of-range temperature");
            }
            done+=count;
        }
    };
    if (profile || trace || diagnostics) advance(std::true_type{});
    else advance(std::false_type{});
}
} // namespace

bool MixedSlab::MaterialCache::matches(const RectilinearGrid& g, const MaterialMap& m,
                                       const Mixed& b, double step, bool walls, double* compare) const
{
    // Three adjacent doubles, no padding (also required by distribute).
    static_assert(std::is_trivially_copyable_v<Material> && sizeof(Material)==3*sizeof(double));
    if (!grid || wall!=walls || !same(step,dt) || !same(b.left,bc.left) || !same(b.right,bc.right)
        || !same(b.bottom,bc.bottom) || !same(b.top,bc.top) || !same(g.x,grid->x) || !same(g.y,grid->y)
        || m.size()!=map.size()) return false;
    const auto before=compare ? stamp() : 0;
    const bool equal=std::memcmp(m.data(),map.data(),map.size()*sizeof(Material))==0;
    if (compare) *compare=seconds(stamp()-before);
    return equal;
}

void MixedSlab::advance_material(int steps, double dt, const RectilinearGrid& grid,
                                 const MaterialMap* root, const Mixed& bc, NonuniformProfile* profile,
                                 MaterialPolicy policy, MaterialTrace* trace, MaterialDiagnostics* diagnostics)
{
    const double start=profile ? MPI_Wtime() : 0;
    // Agree before branching into sequences with different collective counts.
    const bool valid=policy>=MaterialPolicy::base && policy<=MaterialPolicy::wall_reuse;
    const int mode=valid ? -2-static_cast<int>(policy) : -99;
    const auto s=SlabAccess::nonuniform(*this,steps,1,1,dt,grid,bc,0,mode);
    if (!valid) throw std::invalid_argument("unknown MPI material policy");
    const bool batch=policy==MaterialPolicy::batch || policy==MaterialPolicy::both;
    const bool reuse=policy==MaterialPolicy::reuse || policy==MaterialPolicy::wall_reuse;
    const bool wall=policy==MaterialPolicy::wall || policy==MaterialPolicy::wall_reuse;
    const bool compact=policy==MaterialPolicy::compact || policy==MaterialPolicy::both || reuse || wall;
    const double agreed=profile ? MPI_Wtime() : 0;
    if (steps<0 || !(dt>0 && std::isfinite(dt))) throw std::invalid_argument("invalid steps or dt");
    int rank=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    int hit=0;
    double compare=0;
    if (reuse) {
        if (rank==0 && material_cache_ && root)
            hit=material_cache_->matches(grid,*root,bc,dt,wall,diagnostics ? &compare : nullptr);
        MPI_Bcast(&hit,1,MPI_INT,0,MPI_COMM_WORLD);
    }
    if (diagnostics) *diagnostics={hit!=0,0,0,compare};
    std::vector<detail::MaterialRow> scratch;
    std::vector<double> saved;
    const auto width=static_cast<std::size_t>(s.cols);
    if (!hit) {
        std::unique_ptr<MaterialCache> candidate;
        assemble(s,rank,root,grid,bc,dt,compact,wall,scratch,[&] {
            if (batch && steps>1) saved.resize(width*s.part.owned);
            if (trace) trace->assign(steps,{});
            if (reuse) {
                candidate=std::make_unique<MaterialCache>();
                if (rank==0) {
                    candidate->grid=grid;
                    candidate->map=*root;
                    candidate->bc=bc;
                    candidate->dt=dt;
                    candidate->wall=wall;
                }
            }
        });
        if (reuse) {
            candidate->rows=std::move(scratch);
            material_cache_=std::move(candidate);
        }
    } else {
        checked_stage([&] {
            if (!material_cache_) throw std::logic_error("inconsistent slab cache");
            if (trace) trace->assign(steps,{});
        });
    }
    const auto& rows=reuse ? material_cache_->rows : scratch;
    apply_rows(s,rows,steps,batch,saved,profile,trace,diagnostics,start,agreed);
}

struct MaterialOperator::Data {
    std::vector<detail::MaterialRow> rows;
    int cols, height;
    std::uint64_t id;
};

MaterialOperator MixedSlab::prepare_material(double dt, const RectilinearGrid& grid,
                                             const MaterialMap* root, const Mixed& bc)
{
    const auto s=SlabAccess::nonuniform(*this,0,1,1,dt,grid,bc,0,-10);
    if (!(dt>0 && std::isfinite(dt))) throw std::invalid_argument("invalid material dt");
    int rank=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    std::shared_ptr<MaterialOperator::Data> op;
    std::vector<detail::MaterialRow> rows;
    assemble(s,rank,root,grid,bc,dt,true,true,rows,[&] {
        op=std::make_shared<MaterialOperator::Data>();
    });
    op->rows=std::move(rows);
    op->cols=s.cols;
    op->height=s.rows;
    // Collective, serialized MPI_COMM_WORLD operations. Rank zero issues a
    // unique identity only after successful assembly, even for equal inputs.
    // It travels with each copy. No destructor ever needs to call MPI.
    if (!rank) {
        static std::uint64_t last=0;
        op->id=last==std::numeric_limits<std::uint64_t>::max() ? 0 : ++last;
    }
    MPI_Bcast(&op->id,1,MPI_UINT64_T,0,MPI_COMM_WORLD);
    if (!op->id) throw std::overflow_error("material operator IDs exhausted");
    return MaterialOperator(op);
}

void MixedSlab::advance_material(int steps, const MaterialOperator& op, NonuniformProfile* profile,
                                 MaterialTrace* trace, MaterialDiagnostics* diagnostics)
{
    const double start=profile ? MPI_Wtime() : 0;
    const auto& data=*op.data_;
    const auto s=SlabAccess::prepared(*this,steps,data.cols,data.height,data.id);
    const double agreed=profile ? MPI_Wtime() : 0;
    if (diagnostics) *diagnostics={true,0,0,0};
    // Optional tracing may differ by rank. All ranks must observe a failed
    // allocation before any one of them projects or exchanges temperatures.
    checked_stage([&] { if (trace) trace->assign(steps,{}); });
    std::vector<double> unused;
    apply_rows(s,data.rows,steps,false,unused,profile,trace,diagnostics,start,agreed);
}
} // namespace heat2d::distributed
