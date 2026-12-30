#pragma once

#include <vector>

namespace heat2d {
// Dimensions include the two boundary (or halo) layers on each axis.
// Both buffers start at zero. The chosen solver controls the boundary.
class Field {
public:
    Field(int cols, int rows);
    int cols() const { return cols_; }
    int rows() const { return rows_; }
    double at(int i, int j) const;
    void set_inside(int i, int j, double value);

    // Borrowed storage. Reacquire after every swap. exchange_data permits
    // boundary initialization, MPI halo exchange and multi-step reuse of
    // the old storage after its final read.
    const double* current() const { return current_.data(); }
    const double* next() const { return next_.data(); }
    double* next() { return next_.data(); }
    double* exchange_data() { return current_.data(); }
    void swap_buffers() { current_.swap(next_); }

private:
    int cols_, rows_;
    std::vector<double> current_, next_;
};
}
