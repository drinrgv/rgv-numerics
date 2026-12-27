#pragma once

#include <string>
#include <rgv/math/types.hpp>

namespace rgv::io {
struct Table {
  std::vector<std::string> headers;
  rgv::math::Matrix data;
};
} // namespace rgv::io
