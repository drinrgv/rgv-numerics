#include <cmath>
#include <fstream>
#include <functional>
#include <numbers>
#include <rgv/fem/assembly1D.hpp>
#include <rgv/fem/boundary.hpp>
#include <rgv/fem/element1D.hpp>
#include <rgv/fem/evaluation1d.hpp>
#include <rgv/fem/lagrange1d.hpp>
#include <rgv/fem/mapping1d.hpp>
#include <rgv/field/field1d.hpp>
#include <rgv/fvm/boundary_conditions.hpp>
#include <rgv/fvm/diffusion_1d.hpp>
#include <rgv/fvm/source.hpp>
#include <rgv/io/csv.hpp>
#include <rgv/io/printing.hpp>
#include <rgv/io/table.hpp>
#include <rgv/math/gauss_legendre.hpp>
#include <rgv/math/linear_solver.hpp>
#include <rgv/math/types.hpp>
#include <rgv/mesh/generator1d.hpp>

namespace rgv::fvm {
struct Face2D {
  double x;
  double y;
  double area;
};

struct Mesh2D {
  std::size_t Nx;
  std::size_t Ny;

  math::Vector xCenters;
  math::Vector yCenters;

  std::vector<Face2D> xFaces;
  std::vector<Face2D> yFaces;
};

Mesh2D uniformGrid2D(std::size_t Nx, std::size_t Ny, double Lx, double Ly) {
  Mesh2D mesh;

  mesh.Nx = Nx;
  mesh.Ny = Ny;

  mesh.xFaces.resize((Nx + 1) * Ny);
  mesh.yFaces.resize(Nx * (Ny + 1));

  mesh.xCenters.resize(Nx * Ny);
  mesh.yCenters.resize(Nx * Ny);

  const double dx = Lx / Nx;
  const double dy = Ly / Ny;

  // Cell centers
  for (std::size_t i = 0; i < Nx; i++) {
    for (std::size_t j = 0; j < Ny; j++) {
      const std::size_t P = i * Ny + j;

      mesh.xCenters[P] = (i + 0.5) * dx;
      mesh.yCenters[P] = Ly - (j + 0.5) * dy;
    }
  }

  // Vertical faces
  for (std::size_t i = 0; i < Nx + 1; ++i) {
    for (std::size_t j = 0; j < Ny; ++j) {
      const std::size_t f = i * Ny + j;

      mesh.xFaces[f].x = i * dx;
      mesh.xFaces[f].y = Ly - (j + 0.5) * dy;
      mesh.xFaces[f].area = dy;
    }
  }

  // Horizontal faces
  for (std::size_t i = 0; i < Nx; ++i) {
    for (std::size_t j = 0; j < Ny + 1; ++j) {
      const std::size_t f = i * (Ny + 1) + j;

      mesh.yFaces[f].x = (i + 0.5) * dx;
      mesh.yFaces[f].y = Ly - j * dy;
      mesh.yFaces[f].area = dx;
    }
  }

  return mesh;
}
} // namespace rgv::fvm

void exportMesh2D(const rgv::fvm::Mesh2D &mesh) {
  std::ofstream file("results/mesh2d.csv");

  file << "type,id,x,y,area\n";

  for (std::size_t P = 0; P < mesh.xCenters.size(); ++P) {
    file << "cell," << P << "," << mesh.xCenters[P] << "," << mesh.yCenters[P]
         << ",0\n";
  }

  for (std::size_t f = 0; f < mesh.xFaces.size(); ++f) {
    const auto &face = mesh.xFaces[f];

    file << "xFace," << f << "," << face.x << "," << face.y << "," << face.area
         << "\n";
  }

  for (std::size_t f = 0; f < mesh.yFaces.size(); ++f) {
    const auto &face = mesh.yFaces[f];

    file << "yFace," << f << "," << face.x << "," << face.y << "," << face.area
         << "\n";
  }
}

int main() {
  auto mesh = rgv::fvm::uniformGrid2D(10, 6, 5.0, 3.0);

  exportMesh2D(mesh);

  return 0;
}
