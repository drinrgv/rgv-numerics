#pragma once
#include <cstddef>
#include <span>
#include <stdexcept>

namespace rgv::math {
struct QuadraturePoint1D {
  double xi;
  double weight;
};

static constexpr QuadraturePoint1D one[] = {{0.0, 2.0}};

static constexpr QuadraturePoint1D two[] = {{-0.5773502691896257, 1.0},
                                            {0.5773502691896257, 1.0}};

static constexpr QuadraturePoint1D three[] = {{-0.7745966692414834, 5.0 / 9.0},
                                              {0.0, 8.0 / 9.0},
                                              {0.7745966692414834, 5.0 / 9.0}};

inline std::span<const QuadraturePoint1D> gaussLegendre1D(std::size_t n) {
  switch (n) {
  case 1:
    return one;
  case 2:
    return two;
  case 3:
    return three;
  default:
    throw std::invalid_argument("Unsupported number of Gauss points");
  }
}

template <typename F>
double integrate(F func, std::size_t n) {
  auto points = rgv::math::gaussLegendre1D(2);

  double integral = 0.0;

  for (const auto &point : points) {
    integral += point.weight * func(point.xi);
  }

  return integral;
}
} // namespace rgv::math
