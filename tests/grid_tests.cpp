#include "heat2d/grid.hpp"
#include <iostream>
#include <stdexcept>

int main()
{
    using heat2d::index;
    const int cols = 4;
    const int rows = 3;
    if (index(2, 1, 5, 3) != 7 || index(4, 2, 5, 3) != 14) {
        std::cerr << "incorrect stride on 5x3 grid\n";
        return 1;
    }
    try {
        index(5, 0, 5, 3);
        return 1;
    } catch (const std::out_of_range&) {}
    std::size_t expected = 0;
    for (int j = 0; j < rows; ++j) {
        for (int i = 0; i < cols; ++i) {
            const auto actual = index(i, j, cols, rows);
            if (actual != expected) {
                std::cerr << "(" << i << "," << j << ") expected "
                          << expected << ", got " << actual << '\n';
                return 1;
            }
            ++expected;
        }
    }

    const int outside[][2] = {{4, 0}, {-1, 0}, {0, 3}, {0, -1}};
    for (const auto& point : outside) {
        try {
            index(point[0], point[1], cols, rows);
            std::cerr << "accepted invalid coordinate " << point[0] << "," << point[1] << '\n';
            return 1;
        } catch (const std::out_of_range&) {}
    }

    for (int size : {0, -1}) {
        try {
            index(0, 0, size, rows);
            return 1;
        } catch (const std::invalid_argument&) {}
        try {
            index(0, 0, cols, size);
            return 1;
        } catch (const std::invalid_argument&) {}
    }
}
