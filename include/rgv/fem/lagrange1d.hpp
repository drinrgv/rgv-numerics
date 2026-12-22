#pragma once

#include <cstddef>
#include <rgv/math/gauss_legendre.hpp>
#include <rgv/mesh/mesh1d.hpp>
#include <vector>

namespace rgv::fem {
double referenceNode1D(std::size_t i, std::size_t p);

double lagrange1D(std::size_t i, std::size_t p, double xi);

double lagrangeDerivative1D(std::size_t i, std::size_t p, double xi);

std::vector<std::vector<double>> referenceStiffness1D(std::size_t p);

double jacobian1D(double x1, double x2);

std::vector<std::vector<double>> elementStiffness1D(std::size_t p, double x1,
                                                    double x2);

double mapToPhysical1D(double xi, double x1, double x2);

template <typename F>
std::vector<double> elementLoad1D(std::size_t p, double x1, double x2, F f,
                                  std::size_t nGauss) {
  std::vector<double> F_vector(p + 1, 0.0);

  double J = rgv::fem::jacobian1D(x1, x2);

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

void applyDirichlet(std::vector<std::vector<double>> &K, std::vector<double> &F, std::size_t node, double value);

double evaluateSolution1D(const rgv::mesh::Element1D &element, const std::vector<double> u, double xi);
} // namespace rgv::fem
