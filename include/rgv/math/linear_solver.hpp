#pragma once

#include <vector>

namespace rgv::math {

std::vector<double> gaussianElimination(std::vector<std::vector<double>> A,
                                        std::vector<double> b);

} // namespace rgv::math
