#pragma once

#include <rgv/mesh/mesh1d.hpp>
#include <rgv/math/types.hpp>

namespace rgv::fem {
double evaluateSolution1D(const rgv::mesh::Element1D &element, const rgv::math::Vector &u, double xi);
}
