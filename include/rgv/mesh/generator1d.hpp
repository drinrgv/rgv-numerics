#pragma once

#include <cstddef>
#include <rgv/mesh/mesh1d.hpp>

namespace rgv::mesh {
Mesh1D uniformMesh1D(double a, double b, std::size_t N, std::size_t p = 1);
}

namespace rgv::fvm {
Mesh1D uniformGrid1D(double A, double B, std::size_t N);
}
