#pragma once

#include <cstddef>
#include <rgv/math/gauss_legendre.hpp>
#include <rgv/mesh/mesh1d.hpp>
#include <rgv/fem/mapping1d.hpp>

namespace rgv::fem {
double referenceNode1D(std::size_t i, std::size_t p);

double lagrange1D(std::size_t i, std::size_t p, double xi);

double lagrangeDerivative1D(std::size_t i, std::size_t p, double xi);
} // namespace rgv::fem
