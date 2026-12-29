#pragma once

#include <vector>

namespace rgv::math {

using Vector = std::vector<double>;
using Matrix = std::vector<std::vector<double>>;

struct LinearSystem {
    Matrix A;
    Vector b;
};

Matrix zerosMatrix(std::size_t rows, std::size_t columns);
Vector zerosVector(std::size_t N);
}
