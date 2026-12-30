#pragma once
#include <cstddef>

namespace heat2d {
// Zero-based coordinates: i increases rightward, j downward.
std::size_t index(int i, int j, int cols, int rows);
}
