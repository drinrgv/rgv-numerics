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
#include <rgv/io/csv.hpp>
#include <rgv/io/printing.hpp>
#include <rgv/io/table.hpp>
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

enum class BoundaryType { Dirichlet, Neumann };

struct BoundaryCondition {
  BoundaryType type;
  double value;
};

struct Source1D {
  math::Vector Su;
  math::Vector Sp;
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

Source1D uniformSource1D(const Mesh1D &mesh, double q, double area) {
  Source1D source;

  const std::size_t N = mesh.cellCenters.size();

  source.Sp.resize(N);
  source.Su.resize(N);

  for (std::size_t i = 0; i < N; i++) {
    const double dx = mesh.faceCoordinates[i + 1] - mesh.faceCoordinates[i];
    source.Su[i] = q * area * dx;
    source.Sp[i] = 0.0;
  }

  return source;
}

Source1D convectionSink1D(const Mesh1D &mesh, double h, double perimeter,
                          double Tinf) {
  Source1D source;

  const std::size_t N = mesh.cellCenters.size();

  source.Sp.resize(N);
  source.Su.resize(N);

  for (std::size_t i = 0; i < N; i++) {
    const double dx = mesh.faceCoordinates[i + 1] - mesh.faceCoordinates[i];
    source.Su[i] = h * perimeter * Tinf * dx;
    source.Sp[i] = -h * perimeter * dx;
  }

  return source;
}

math::LinearSystem
assembleSteadyStateDiffusion1D(const Mesh1D &mesh, double gamma, double area,
                               const BoundaryCondition &left,
                               const BoundaryCondition &right,
                               const Source1D &source) {
  math::LinearSystem linearSystem;

  const std::size_t N = mesh.cellCenters.size();

  linearSystem.A = math::zerosMatrix(N, N);
  linearSystem.b = math::zerosVector(N);

  {
    const double dxAP = mesh.cellCenters[0] - mesh.faceCoordinates[0];
    const double dxPE = mesh.cellCenters[1] - mesh.cellCenters[0];

    double SuBoundary;
    double SpBoundary;

    if (left.type == BoundaryType::Dirichlet) {
      SpBoundary = (-gamma * area) / dxAP;
      SuBoundary = (gamma * area * left.value) / dxAP;
    }

    if (left.type == BoundaryType::Neumann) {
      SpBoundary = 0;
      SuBoundary = 0;
    }

    const double SpTotal = source.Sp[0] + SpBoundary;
    const double SuTotal = source.Su[0] + SuBoundary;
    const double aE = (gamma * area) / dxPE;
    const double aP = aE - SpTotal;

    linearSystem.A[0][0] = aP;
    linearSystem.A[0][1] = -aE;

    linearSystem.b[0] = SuTotal;
  }

  for (std::size_t i = 1; i < N - 1; i++) {
    const double dxWP = mesh.cellCenters[i] - mesh.cellCenters[i - 1];
    const double dxPE = mesh.cellCenters[i + 1] - mesh.cellCenters[i];

    const double aW = (gamma * area) / dxWP;
    const double aE = (gamma * area) / dxPE;
    const double aP = aW + aE - source.Sp[i];

    linearSystem.A[i][i - 1] = -aW;
    linearSystem.A[i][i] = aP;
    linearSystem.A[i][i + 1] = -aE;

    linearSystem.b[i] = source.Su[i];
  }

  {
    const double dxPB = mesh.faceCoordinates[N] - mesh.cellCenters[N - 1];
    const double dxWP = mesh.cellCenters[N - 1] - mesh.cellCenters[N - 2];

    double SuBoundary;
    double SpBoundary;

    if (right.type == BoundaryType::Dirichlet) {
      SpBoundary = (-gamma * area) / dxPB;
      SuBoundary = (gamma * area * right.value) / dxPB;
    }

    if (right.type == BoundaryType::Neumann) {
      SpBoundary = 0;
      SuBoundary = 0;
    }

    const double SpTotal = source.Sp[N - 1] + SpBoundary;
    const double SuTotal = source.Su[N - 1] + SuBoundary;
    const double aW = (gamma * area) / dxWP;
    const double aP = aW - SpTotal;

    linearSystem.A[N - 1][N - 1] = aP;
    linearSystem.A[N - 1][N - 2] = -aW;

    linearSystem.b[N - 1] = SuTotal;
  }

  return linearSystem;
}
} // namespace rgv::fvm

int main() {
  rgv::fvm::Mesh1D mesh = rgv::fvm::uniformGrid1D(0.0, 1.0, 10);

  rgv::fvm::Source1D source = rgv::fvm::convectionSink1D(mesh, 25.0, 1.0, 20.0);

  rgv::fvm::BoundaryCondition left{rgv::fvm::BoundaryType::Dirichlet, 100.0};
  rgv::fvm::BoundaryCondition right{rgv::fvm::BoundaryType::Neumann, 0.0};

  rgv::math::LinearSystem linearSystem =
      rgv::fvm::assembleSteadyStateDiffusion1D(mesh, 1.0, 1.0, left, right,
                                               source);

  rgv::io::printSystem(linearSystem.A, linearSystem.b);

  rgv::math::Vector solution = rgv::math::gaussianElimination(linearSystem);

  rgv::io::printSolution(mesh.cellCenters, solution);

  rgv::io::Table table;

  table.headers = {"x", "FVM"};

  for (std::size_t i = 0; i < solution.size(); ++i) {
    table.data.push_back({mesh.cellCenters[i], solution[i]});
  }

  rgv::io::writeCSV("results.csv", table);

  return 0;
}
