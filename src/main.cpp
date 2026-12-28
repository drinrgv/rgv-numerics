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

namespace rgv::math {
Matrix zerosMatrix(std::size_t rows, std::size_t columns) {
  return Matrix(rows, Vector(columns, 0.0));
}

Vector zerosVector(std::size_t N) { return Vector(N, 0.0); }
} // namespace rgv::math

namespace rgv::fvm {
struct Mesh1D {
  math::Vector faceCoordinates;
  math::Vector cellCenters;
};

Mesh1D uniformGrid1D(double A, double B, std::size_t N) {
  if (N == 0) {
    throw std::invalid_argument("N needs to be greater than zero");
  }

  if (A >= B) {
    throw std::invalid_argument("B needs to be bigger than A");
  }

  Mesh1D mesh;

  mesh.cellCenters.resize(N);
  mesh.faceCoordinates.resize(N + 1);

  const double cellWidth = (B - A) / N;

  for (std::size_t i = 0; i < N; i++) {
    mesh.cellCenters[i] = A + (i + 0.5) * cellWidth;
    mesh.faceCoordinates[i] = A + i * cellWidth;
  }

  mesh.faceCoordinates[N] = B;

  return mesh;
}

math::LinearSystem assembleSteadyStateDiffusion1D(const Mesh1D &mesh,
                                                  double gamma, double area,
                                                  double phiLeft,
                                                  double phiRight) {
  math::LinearSystem linearSystem;

  const std::size_t N = mesh.cellCenters.size();

  linearSystem.A = math::zerosMatrix(N, N);
  linearSystem.b = math::zerosVector(N);

  {
    const double dxAP = mesh.cellCenters[0] - mesh.faceCoordinates[0];
    const double dxPE = mesh.cellCenters[1] - mesh.cellCenters[0];

    const double Sp = (-gamma * area) / dxAP;
    const double Su = (gamma * area * phiLeft) / dxAP;
    const double aE = (gamma * area) / dxPE;
    const double aP = aE - Sp;

    linearSystem.A[0][0] = aP;
    linearSystem.A[0][1] = -aE;

    linearSystem.b[0] = Su;
  }

  for (std::size_t i = 1; i < N - 1; i++) {
    const double dxWP = mesh.cellCenters[i] - mesh.cellCenters[i - 1];
    const double dxPE = mesh.cellCenters[i + 1] - mesh.cellCenters[i];

    const double aW = (gamma * area) / dxWP;
    const double aE = (gamma * area) / dxPE;
    const double aP = aW + aE;

    linearSystem.A[i][i - 1] = -aW;
    linearSystem.A[i][i] = aP;
    linearSystem.A[i][i + 1] = -aE;
  }

  {
    const double dxPB = mesh.faceCoordinates[N] - mesh.cellCenters[N - 1];
    const double dxWP = mesh.cellCenters[N - 1] - mesh.cellCenters[N - 2];

    const double Sp = (-gamma * area) / dxPB;
    const double Su = (gamma * area * phiRight) / dxPB;
    const double aW = (gamma * area) / dxWP;
    const double aP = aW - Sp;

    linearSystem.A[N - 1][N - 1] = aP;
    linearSystem.A[N - 1][N - 2] = -aW;

    linearSystem.b[N - 1] = Su;
  }

  return linearSystem;
}
} // namespace rgv::fvm

int main() {
  rgv::fvm::Mesh1D mesh = rgv::fvm::uniformGrid1D(0.0, 0.5, 5);

  rgv::math::LinearSystem linearSystem = rgv::fvm::assembleSteadyStateDiffusion1D(mesh, 1000.0, 0.01, 100, 500);

  rgv::io::printSystem(linearSystem.A, linearSystem.b);

  rgv::math::Vector solution = rgv::math::gaussianElimination(linearSystem);

  rgv::io::printSolution(mesh.cellCenters, solution);

  return 0;
}
