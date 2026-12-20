#include <rgv/fem/lagrange1d.hpp>

namespace rgv::fem {
double referenceNode1D(std::size_t i, std::size_t p) {
  return ((2.0 * i) / p) - 1.0;
}

double lagrange1D(std::size_t i, std::size_t p, double xi) {
  double product = 1.0;

  double referenceCoordinateI = referenceNode1D(i, p);

  for (int j = 0; j <= p; j++) {
    if (i != j) {
      double referenceCoordinateJ = referenceNode1D(j, p);

      double numerator = xi - referenceCoordinateJ;
      double denominator = referenceCoordinateI - referenceCoordinateJ;

      product *= numerator / denominator;
    }
  }

  return product;
}
} // namespace rgv::fem
