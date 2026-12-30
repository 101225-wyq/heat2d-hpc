#pragma once
#include "heat2d/mixed.hpp"
#include <vector>

namespace heat2d {
// Node-centred grid. A positive bias clusters points near the first endpoint.
class Axis {
public:
    explicit Axis(std::vector<double> nodes);
    static Axis stretched(int intervals, double length, double bias);
    int size() const { return static_cast<int>(nodes_.size()); }
    double node(int i) const { return nodes_.at(i); }
    double spacing(int i) const; // distance between nodes i and i+1
    double width(int i) const;   // control volume width at node i

private:
    std::vector<double> nodes_;
};

struct RectilinearGrid {
    Axis x, y;
};

// Optional diagnostics for one advance, in seconds. No I/O or scatter/gather.
// wait means mean OpenMP barrier time or MPI argument/coordinate agreement.
// MPI fields are local to each rank. OpenMP compute is a team average.
struct NonuniformProfile {
    double setup=0, compute=0, wait=0, halo=0, reduce=0, checkpoint=0;
};

// Constant material properties. Only free nodes restrict the explicit step.
double nonuniform_dt_limit(const RectilinearGrid& grid, double alpha, double k, const Mixed& bc);

// As in advance_mixed, project fixed temperatures even for zero steps.
// Validate geometry, coefficients and timestep before writing either buffer.
void advance_nonuniform(Field& field, int steps, double alpha, double k, double dt,
                        const RectilinearGrid& grid, const Mixed& bc,
                        NonuniformProfile* profile=nullptr);
} // namespace heat2d
