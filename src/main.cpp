#include <cmath>
#include <functional>
#include <numbers>
#include <rgv/fem/assembly1D.hpp>
#include <rgv/fem/boundary.hpp>
#include <rgv/fem/element1D.hpp>
#include <rgv/fem/evaluation1d.hpp>
#include <rgv/fem/lagrange1d.hpp>
#include <rgv/fem/mapping1d.hpp>
#include <rgv/field/field1d.hpp>
#include <rgv/io/printing.hpp>
#include <rgv/math/gauss_legendre.hpp>
#include <rgv/math/linear_solver.hpp>
#include <rgv/math/types.hpp>
#include <rgv/mesh/generator1d.hpp>

int main() {
  rgv::mesh::Mesh1D mesh = rgv::mesh::uniformMesh1D(0.0, 1.0, 4, 1);
  rgv::field::Field1D field =
      rgv::field::createField(mesh, [](double x) { return std::sin(x); });

  auto f = [](double x) {
    constexpr double pi = std::numbers::pi;
    return pi * pi * std::sin(pi * x);
  };

  std::size_t n = mesh.nodes.size();

  auto [K, F] = rgv::fem::assemblePoisson1D(mesh, f, 3);

  rgv::fem::applyDirichlet(K, F, 0, 0.0);
  rgv::fem::applyDirichlet(K, F, n - 1, 0.0);

  rgv::io::printSystem(K, F);

  return 0;
}
