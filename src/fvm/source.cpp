#include <rgv/fvm/source.hpp>

namespace rgv::fvm {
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
} // namespace rgv::fvm
