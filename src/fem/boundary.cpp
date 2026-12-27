#pragma once

#include <rgv/fem/boundary.hpp>

namespace rgv::fem {
void applyDirichlet(std::vector<std::vector<double>> &K, std::vector<double> &F, std::size_t node, double value) {
  std::size_t n = F.size();

  for (std::size_t i = 0; i < n; i++) {
    F[i] = F[i] - (K[i][node] * value);

    K[node][i] = 0.0;
    K[i][node] = 0.0;
  }

  K[node][node] = 1.0;
  F[node] = value;
}
}
