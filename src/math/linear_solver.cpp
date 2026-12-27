#include <rgv/math/linear_solver.hpp>

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

namespace rgv::math {

std::vector<double> gaussianElimination(std::vector<std::vector<double>> A,
                                        std::vector<double> b) {
  std::size_t n = A.size();

  for (std::size_t k = 0; k + 1 < n; k++) {

    std::size_t pivot = k;

    for (std::size_t i = k + 1; i < n; ++i) {
      if (std::abs(A[i][k]) > std::abs(A[pivot][k])) {
        pivot = i;
      }
    }

    if (A[pivot][k] == 0.0) {
      throw std::runtime_error("Singular matrix");
    }

    if (pivot != k) {
      std::swap(A[k], A[pivot]);
      std::swap(b[k], b[pivot]);
    }

    for (std::size_t i = k + 1; i < n; i++) {
      double factor = A[i][k] / A[k][k];

      for (std::size_t j = k; j < n; j++) {
        A[i][j] -= factor * A[k][j];
      }

      b[i] -= factor * b[k];
    }
  }

  std::vector<double> x(n, 0.0);

  for (std::size_t i = n; i > 0;) {
    --i;

    double sum = 0.0;

    for (std::size_t j = i + 1; j < n; ++j) {
      sum += A[i][j] * x[j];
    }

    if (A[i][i] == 0.0) {
      throw std::runtime_error("Singular matrix");
    }

    x[i] = (b[i] - sum) / A[i][i];
  }

  return x;
}

} // namespace rgv::math
