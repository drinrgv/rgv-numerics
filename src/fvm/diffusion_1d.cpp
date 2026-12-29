#include <rgv/math/types.hpp>
#include <rgv/fvm/boundary_conditions.hpp>
#include <rgv/mesh/mesh1d.hpp>
#include <rgv/fvm/source.hpp>

namespace rgv::fvm {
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
