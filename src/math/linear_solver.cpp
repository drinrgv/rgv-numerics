#include <rgv/math/linear_solver.hpp>

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <rgv/math/types.hpp>

namespace rgv::math {

Vector gaussianElimination(LinearSystem linearSystem) {
  std::size_t n = linearSystem.A.size();

  for (std::size_t k = 0; k + 1 < n; k++) {

    std::size_t pivot = k;

    for (std::size_t i = k + 1; i < n; ++i) {
      if (std::abs(linearSystem.A[i][k]) > std::abs(linearSystem.A[pivot][k])) {
        pivot = i;
      }
    }

    if (linearSystem.A[pivot][k] == 0.0) {
      throw std::runtime_error("Singular matrix");
    }

    if (pivot != k) {
      std::swap(linearSystem.A[k], linearSystem.A[pivot]);
      std::swap(linearSystem.b[k], linearSystem.b[pivot]);
    }

    for (std::size_t i = k + 1; i < n; i++) {
      double factor = linearSystem.A[i][k] / linearSystem.A[k][k];

      for (std::size_t j = k; j < n; j++) {
        linearSystem.A[i][j] -= factor * linearSystem.A[k][j];
      }

      linearSystem.b[i] -= factor * linearSystem.b[k];
    }
  }

  Vector x(n, 0.0);

  for (std::size_t i = n; i > 0;) {
    --i;

    double sum = 0.0;

    for (std::size_t j = i + 1; j < n; ++j) {
      sum += linearSystem.A[i][j] * x[j];
    }

    if (linearSystem.A[i][i] == 0.0) {
      throw std::runtime_error("Singular matrix");
    }

    x[i] = (linearSystem.b[i] - sum) / linearSystem.A[i][i];
  }

  return x;
}

} // namespace rgv::math
