#include <rgv/fem/lagrange1d.hpp>
#include <rgv/math/gauss_legendre.hpp>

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

double lagrangeDerivative1D(std::size_t i, std::size_t p, double xi) {
  double sum = 0.0;

  double referenceCoordinateI = referenceNode1D(i, p);

  for (std::size_t k = 0; k <= p; k++) {
    if (k == i)
      continue;

    double referenceCoordinateK = referenceNode1D(k, p);

    double product = 1.0 / (referenceCoordinateI - referenceCoordinateK);

    for (std::size_t j = 0; j <= p; j++) {
      if (j != i && j != k) {
        double referenceCoordinateJ = referenceNode1D(j, p);

        double numerator = xi - referenceCoordinateJ;
        double denominator = referenceCoordinateI - referenceCoordinateJ;

        product *= numerator / denominator;
      }
    }

    sum += product;
  }

  return sum;
}

std::vector<std::vector<double>> referenceStiffness1D(std::size_t p) {
  std::vector<std::vector<double>> K(p + 1, std::vector<double>(p + 1, 0.0));

  for (std::size_t i = 0; i <= p; i++) {
    for (std::size_t j = 0; j <= p; j++) {
      auto product = [i, j, p](double xi) {
        return (rgv::fem::lagrangeDerivative1D(i, p, xi) *
                rgv::fem::lagrangeDerivative1D(j, p, xi));
      };

      K[i][j] = rgv::math::integrate(product, p);
    }
  }

  return K;
}
} // namespace rgv::fem
