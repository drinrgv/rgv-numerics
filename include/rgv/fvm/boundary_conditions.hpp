#pragma once

namespace rgv::fvm {
enum class BoundaryType { Dirichlet, Neumann };

struct BoundaryCondition {
  BoundaryType type;
  double value;
};
}
