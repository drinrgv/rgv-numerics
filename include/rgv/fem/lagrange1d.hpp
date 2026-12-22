#pragma once

#include <cstddef>
#include <vector>

namespace rgv::fem {
double referenceNode1D(std::size_t i, std::size_t p);

double lagrange1D(std::size_t i, std::size_t p, double xi);

double lagrangeDerivative1D(std::size_t i, std::size_t p, double xi);

std::vector<std::vector<double>> referenceStiffness1D(std::size_t p);
}
