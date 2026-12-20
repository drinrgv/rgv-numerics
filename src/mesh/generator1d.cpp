#include <rgv/mesh/generator1d.hpp>

namespace rgv::mesh {
Mesh1D uniformMesh1D(double a, double b, std::size_t N, std::size_t p) {
  Mesh1D mesh;

  mesh.nodes.resize((N * p) + 1);
  mesh.elements.reserve(N);

  double h = (b - a) / (mesh.nodes.size() - 1);

  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    mesh.nodes[i].x = a + i * h;
  }

  for (std::size_t i = 0; i < N; i++) {
    Element1D element;

    for (std::size_t j = 0; j <= p; j++) {
      element.nodeIDs.push_back(i * p + j);
    }

    mesh.elements.push_back(element);
  }

  return mesh;
}
}
