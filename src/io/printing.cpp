#include <iomanip>
#include <iostream>
#include <rgv/io/printing.hpp>
#include <rgv/math/types.hpp>

namespace rgv::io {
void printMatrix(const math::Matrix &A) {
  for (const auto &row : A) {
    for (double value : row) {
      std::cout << std::setw(12) << value;
    }
    std::cout << '\n';
  }
}
void printVector(const math::Vector &v) {
  for (const auto &value : v) {
    std::cout << std::setw(12) << value;
  }
  std::cout << '\n';
}

void printSystem(const math::Matrix &A, const math::Vector &b) {

  for (std::size_t i = 0; i < A.size(); ++i) {

    for (double value : A[i]) {
      std::cout << std::setw(12) << value;
    }

    std::cout << "  |" << std::setw(12) << b[i] << '\n';
  }
}
} // namespace rgv::io
