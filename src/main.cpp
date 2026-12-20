#include <cmath>
#include <cstddef>
#include <fstream>
#include <functional>
#include <iostream>
#include <vector>

struct Point1 {
  double x;
};

struct Element1D {
  std::vector<std::size_t> nodeIDs;

  std::size_t degree() const { return nodeIDs.size() - 1; }
};

struct Mesh1D {
  std::vector<Point1> nodes;
  std::vector<Element1D> elements;
};

struct Field1D {
  const Mesh1D &mesh;
  std::vector<double> u;
};

Mesh1D uniformMesh1D(double a, double b, std::size_t N, std::size_t p = 1) {
  Mesh1D mesh;

  mesh.nodes.resize((N * p) + 1);
  mesh.elements.reserve(N);

  double h = (b - a) / (mesh.nodes.size() - 1);

  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    mesh.nodes[i].x = a + i * h;
  }

  for (std::size_t i = 0; i < N; i++) {
    Element1D element;

    for (std::size_t j = 0; j <= p; j++) {
      element.nodeIDs.push_back(i * p + j);
    }

    mesh.elements.push_back(element);
  }

  return mesh;
}
Field1D createField(const Mesh1D& mesh, double value) {
    Field1D field{mesh, std::vector<double>(mesh.nodes.size(), value)};

    return field;
}

Field1D createField(const Mesh1D& mesh,
                    std::function<double(double)> func) {
    Field1D field = createField(mesh, 0.0);

    for (std::size_t i = 0; i < field.u.size(); ++i) {
        field.u[i] = func(mesh.nodes[i].x);
    }

    return field;
}

int main() {
  Mesh1D mesh = uniformMesh1D(0.0, 10.0, 100);
  Field1D field = createField(mesh, [](double x) { return std::sin(x); });

  std::ofstream file("results/results.csv");

  return 0;
}
