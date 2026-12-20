#pragma once

#include <cstddef>

namespace rgv::fem {
double referenceNode1D(std::size_t i, std::size_t p);

double lagrange1D(std::size_t i, std::size_t p, double xi);
}
