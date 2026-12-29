#include <rgv/mesh/generator1d.hpp>

#include <limits>
#include <stdexcept>

namespace rgv::mesh {

Mesh1D uniformMesh1D(double a, double b,
                     std::size_t numElements,
                     std::size_t p) {

    if (b <= a) {
        throw std::invalid_argument("Invalid domain: b must exceed a");
    }

    if (numElements == 0) {
        throw std::invalid_argument("Number of elements must be positive");
    }

    if (p == 0) {
        throw std::invalid_argument("Polynomial order must be positive");
    }

    if (numElements > (std::numeric_limits<std::size_t>::max() - 1) / p) {
        throw std::overflow_error("Mesh node count exceeds size_t range");
    }

    Mesh1D mesh;

    const std::size_t numNodes = numElements * p + 1;

    const double elementLength = (b - a) / numElements;
    const double nodeSpacing = elementLength / p;

    mesh.nodes.resize(numNodes);
    mesh.elements.resize(numElements);

    // Generate uniformly spaced nodes
    for (std::size_t i = 0; i < numNodes; ++i) {
        mesh.nodes[i].x = a + i * nodeSpacing;
    }

    mesh.nodes.back().x = b;

    // Generate element connectivity
    for (std::size_t e = 0; e < numElements; ++e) {
        auto& element = mesh.elements[e];

        element.nodeIDs.resize(p + 1);

        for (std::size_t i = 0; i <= p; ++i) {
            element.nodeIDs[i] = e * p + i;
        }
    }

    return mesh;
}

} // namespace rgv::mesh

namespace rgv::fvm {
Mesh1D uniformGrid1D(double A, double B, std::size_t N) {
  if (N == 0) {
    throw std::invalid_argument("N needs to be greater than zero");
  }

  if (A >= B) {
    throw std::invalid_argument("B needs to be bigger than A");
  }

  Mesh1D mesh;

  mesh.cellCenters.resize(N);
  mesh.faceCoordinates.resize(N + 1);

  const double cellWidth = (B - A) / N;

  for (std::size_t i = 0; i < N; i++) {
    mesh.cellCenters[i] = A + (i + 0.5) * cellWidth;
    mesh.faceCoordinates[i] = A + i * cellWidth;
  }

  mesh.faceCoordinates[N] = B;

  return mesh;
}
}
