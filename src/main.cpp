#include <cmath>
#include <functional>
#include <iostream>
#include <rgv/fem/lagrange1d.hpp>
#include <rgv/field/field1d.hpp>
#include <rgv/mesh/generator1d.hpp>

int main() {
  rgv::mesh::Mesh1D mesh = rgv::mesh::uniformMesh1D(0.0, 10.0, 100);
  rgv::field::Field1D field =
      rgv::field::createField(mesh, [](double x) { return std::sin(x); });

  for (int i = 0; i <= 2; ++i) {
    for (int j = 0; j <= 2; ++j) {
      double xi = rgv::fem::referenceNode1D(j, 2);

      std::cout << rgv::fem::lagrange1D(i, 2, xi) << " ";
    }

    std::cout << '\n';
  }

  // partition of unity test

  std::size_t p = 2;
  double tolerance = 1e-12;

  for (int j = 0; j <= 20; ++j) {
    double xi = -1.0 + j * 0.1;
    double sum = 0.0;

    for (std::size_t i = 0; i <= p; ++i) {
      sum += rgv::fem::lagrange1D(i, p, xi);
    }

    double error = std::abs(sum - 1.0);

    std::cout << "xi = " << xi << " | sum = " << sum << " | error = " << error
              << '\n';

    if (error > tolerance) {
      std::cout << "Test failed!\n";
      return 1;
    }
  }

  std::cout << "Partition of unity test passed!\n";

  return 0;
}
