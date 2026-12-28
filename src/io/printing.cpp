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

void printSolution(const math::Vector &coordinates,
                   const math::Vector &solution) {
  if (coordinates.size() != solution.size()) {
    throw std::invalid_argument(
        "Coordinates and solution must have equal sizes");
  }

  std::cout << std::setw(8) << "Index" << std::setw(16) << "x" << std::setw(16)
            << "phi" << '\n';

  for (std::size_t i = 0; i < coordinates.size(); ++i) {
    std::cout << std::setw(8) << i << std::setw(16) << coordinates[i]
              << std::setw(16) << solution[i] << '\n';
  }
}
} // namespace rgv::io
