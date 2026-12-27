#pragma once

#include <rgv/fem/evaluation1d.hpp>
#include <rgv/fem/lagrange1d.hpp>

namespace rgv::fem {
double evaluateSolution1D(const rgv::mesh::Element1D &element, const std::vector<double> &u, double xi) {
  double uh = 0.0;

  std::size_t p = element.degree();

  for (std::size_t i = 0; i <= p; ++i) {

    std::size_t I = element.nodeIDs[i];

    double Ni = rgv::fem::lagrange1D(i, p, xi);

    uh += u[I] * Ni;
  }

  return uh;
}
}
