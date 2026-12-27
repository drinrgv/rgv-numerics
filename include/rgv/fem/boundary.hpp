#pragma once

#include <rgv/math/types.hpp>

namespace rgv::fem {
void applyDirichlet(rgv::math::Matrix &K, rgv::math::Vector &F, std::size_t node, double value);
}
