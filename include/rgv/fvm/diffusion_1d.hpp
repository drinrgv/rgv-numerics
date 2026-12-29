#pragma once

#include <rgv/fvm/boundary_conditions.hpp>
#include <rgv/fvm/source.hpp>
#include <rgv/mesh/mesh1d.hpp>

namespace rgv::fvm {
math::LinearSystem
assembleSteadyStateDiffusion1D(const Mesh1D &mesh, double gamma, double area,
                               const BoundaryCondition &left,
                               const BoundaryCondition &right,
                               const Source1D &source);
}
