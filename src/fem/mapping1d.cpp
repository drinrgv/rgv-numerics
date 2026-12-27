#pragma once

#include <rgv/fem/mapping1d.hpp>

namespace rgv::fem {
double jacobian1D(double x1, double x2) { return (x2 - x1) / 2.0; }

double mapToPhysical1D(double xi, double x1, double x2) {
  return ((1.0-xi)/2.0)*x1 + (((1.0+xi)/2.0)*x2);
}
}
