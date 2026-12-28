#pragma once

#include <rgv/math/types.hpp>
#include <rgv/fem/mapping1d.hpp>
#include <rgv/fem/lagrange1d.hpp>

namespace rgv::fem {
rgv::math::Matrix referenceStiffness1D(std::size_t p);

rgv::math::Matrix elementStiffness1D(std::size_t p, double x1,
                                                    double x2);
template <typename F>
rgv::math::Vector elementLoad1D(std::size_t p, double x1, double x2, F f, std::size_t nGauss) {
  std::vector<double> F_vector(p + 1, 0.0);

  double J = jacobian1D(x1, x2);

  for (std::size_t i = 0; i <= p; i++) {

    auto integrand = [i, p, x1, x2, J, f](double xi) {
      double x = rgv::fem::mapToPhysical1D(xi, x1, x2);

      double Ni = rgv::fem::lagrange1D(i, p, xi);

      double fi = f(x);

      return J * fi * Ni;
    };

    F_vector[i] = rgv::math::integrate(integrand, nGauss);
  }

  return F_vector;
}
}
