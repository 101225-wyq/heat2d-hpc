#include "heat2d/grid.hpp"
#include <iostream>

int main()
{
    constexpr int cols = 4;
    constexpr int rows = 3;
    for (int j = 0; j < rows; ++j) {
        for (int i = 0; i < cols; ++i) {
            std::cout << heat2d::index(i, j, cols, rows)
                      << (i + 1 == cols ? '\n' : ' ');
        }
    }
}
