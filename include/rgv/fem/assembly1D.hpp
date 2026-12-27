#pragma once

#include <rgv/fem/lagrange1d.hpp>
#include <rgv/fem/element1D.hpp>
#include <rgv/math/types.hpp>
#include <rgv/mesh/mesh1d.hpp>

namespace rgv::fem {

template <typename Source>
math::LinearSystem assemblePoisson1D(const mesh::Mesh1D &mesh, Source source,
                                     std::size_t nGauss) {
  std::size_t n = mesh.nodes.size();

  math::Matrix K(n, math::Vector(n, 0.0));
  math::Vector F(n, 0.0);

  for (const auto &element : mesh.elements) {
    std::size_t p = element.degree();

    std::size_t FirstID = element.nodeIDs.front();
    std::size_t LastID = element.nodeIDs.back();

    double x1 = mesh.nodes[FirstID].x;
    double x2 = mesh.nodes[LastID].x;

    std::vector<std::vector<double>> Ke =
        rgv::fem::elementStiffness1D(p, x1, x2);

    std::vector<double> Fe = rgv::fem::elementLoad1D(p, x1, x2, source, 3);

    for (std::size_t i = 0; i <= p; i++) {
      std::size_t I = element.nodeIDs[i];

      F[I] += Fe[i];
      for (std::size_t j = 0; j <= p; ++j) {
        std::size_t J = element.nodeIDs[j];

        K[I][J] += Ke[i][j];
      }
    }
  }

  return {K, F};
}

} // namespace rgv::fem
