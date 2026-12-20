#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <vector>

struct Element1D {
  int node1;
  int node2;
};

struct Mesh1D {
  std::vector<double> nodes;
  std::vector<Element1D> elements;
};

struct Field1D {
  Mesh1D mesh;
  std::vector<double> u;
};

Mesh1D uniformMesh1D(double a, double b, int N) {
  Mesh1D mesh;

  double h = (b - a) / N;
  mesh.nodes.resize(N + 1);
  mesh.elements.resize(N);

  mesh.nodes[0] = a;

  for (int i = 1; i <= N; i++) {
    mesh.nodes[i] = a + (i * h);
    mesh.elements[i - 1] = Element1D{i - 1, i};
  }

  return mesh;
}

Field1D createField(const Mesh1D &mesh, double value) {
  Field1D field;
  field.mesh = mesh;
  field.u = std::vector<double>(mesh.nodes.size(), value);

  return field;
}

Field1D createField(const Mesh1D &mesh, std::function<double(double)> func) {
  Field1D field = createField(mesh, 0.0);

  for (int i = 0; i < field.u.size(); i++) {
    field.u[i] = func(mesh.nodes[i]);
  }

  return field;
}

int main() {
  Mesh1D mesh = uniformMesh1D(0.0, 10.0, 100);
  Field1D field = createField(mesh, [](double x) { return std::sin(x); });

  std::ofstream file("results/results.csv");

  file << "x,u\n";

  for (int i = 0; i < mesh.nodes.size(); i++) {
    file << mesh.nodes[i] << "," << field.u[i] << "\n";
  }

  file.close();

  return 0;
}
