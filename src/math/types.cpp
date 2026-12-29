#include <rgv/math/types.hpp>

namespace rgv::math {
Matrix zerosMatrix(std::size_t rows, std::size_t columns) {
  return Matrix(rows, Vector(columns, 0.0));
}

Vector zerosVector(std::size_t N) { return Vector(N, 0.0); }
} // namespace rgv::math
