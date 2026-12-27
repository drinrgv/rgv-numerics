#pragma once

#include <rgv/fem/element1D.hpp>

namespace rgv::fem {
std::vector<std::vector<double>> referenceStiffness1D(std::size_t p) {
  std::vector<std::vector<double>> K(p + 1, std::vector<double>(p + 1, 0.0));

  for (std::size_t i = 0; i <= p; i++) {
    for (std::size_t j = 0; j <= p; j++) {
      auto product = [i, j, p](double xi) {
        return (lagrangeDerivative1D(i, p, xi) *
                lagrangeDerivative1D(j, p, xi));
      };

      K[i][j] = rgv::math::integrate(product, p);
    }
  }

  return K;
}

std::vector<std::vector<double>> elementStiffness1D(std::size_t p, double x1,
                                                    double x2) {
  std::vector<std::vector<double>> K = referenceStiffness1D(p);

  const double jacobian = jacobian1D(x1, x2);

  for (std::size_t i = 0; i <= p; i++) {
    for (std::size_t j = 0; j <= p; j++) {
      K[i][j] *= (1 / jacobian);
    }
  }

  return K;
}
}
