#pragma once

#include <cstddef>
#include <vector>
#include <rgv/math/types.hpp>

namespace rgv::mesh {
struct Node1D {
  double x;
};

struct Element1D {
  std::vector<std::size_t> nodeIDs;

  std::size_t degree() const { return nodeIDs.size() - 1; }
};

struct Mesh1D {
  std::vector<Node1D> nodes;
  std::vector<Element1D> elements;
};
} // namespace rgv::mesh

namespace rgv::fvm {
struct Mesh1D {
  math::Vector faceCoordinates;
  math::Vector cellCenters;
};
}
