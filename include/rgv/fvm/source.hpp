#pragma once

#include <rgv/math/types.hpp>
#include <rgv/mesh/mesh1d.hpp>

namespace rgv::fvm {
struct Source1D {
  math::Vector Su;
  math::Vector Sp;
};

Source1D uniformSource1D(const Mesh1D &mesh, double q, double area);

Source1D convectionSink1D(const Mesh1D &mesh, double h, double perimeter, double Tinf);
} // namespace rgv::fvm
