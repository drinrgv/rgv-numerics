#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <functional>

struct grid1D {
  int N;
  double h;
  std::vector<double> x;
};

struct field1D {
  const grid1D &grid;
  std::vector<double> values;
};

grid1D uniformGrid1D(double a, double b, int N) {
  grid1D grid;
  grid.N = N;
  grid.h = (b - a) / N;
  grid.x.resize(N + 1);

  for (int i = 0; i <= N; i++) {
    grid.x[i] = a + (i * grid.h);
  }

  return grid;
}

field1D createField(const grid1D& grid, double value) {
  field1D field{grid, std::vector<double>(grid.N + 1, value)};

  return field;
}

field1D createField(const grid1D& grid, std::function<double(double)> func) {
  field1D field = createField(grid, 0.0);

  for (int i = 0; i <= grid.N; i++) {
    field.values[i] = func(grid.x[i]);
  }

  return field;
}

field1D firstDerivative(const field1D &u) {
  int N = u.grid.N;
  double h = u.grid.h;

  field1D du = createField(u.grid, 0.0);

  // Left boundary
  du.values[0] = (-3 * u.values[0] + 4 * u.values[1] - u.values[2]) / (2 * h);

  // Interior points
  for (int i = 1; i < N; i++) {
    du.values[i] = (u.values[i + 1] - u.values[i - 1]) / (2 * h);
  }

  // Right boundary
  du.values[N] =
      (3 * u.values[N] - 4 * u.values[N - 1] + u.values[N - 2]) / (2 * h);

  return du;
}

field1D secondDerivative(const field1D &u) {

  int N = u.grid.N;
  double h = u.grid.h;

  field1D d2u = createField(u.grid, 0.0);
  // Left boundary

  // Interior points
  for (int i = 1; i < N; i++) {
    d2u.values[i] =
        (u.values[i - 1] - (2 * u.values[i]) + u.values[i + 1]) / (h * h);
  }

  // Right boundary

  return d2u;
}

int main() {
  grid1D grid = uniformGrid1D(0, 10, 100);

  field1D u = createField(grid, [](double x) { return std::sin(x); });

  field1D du = firstDerivative(u);

  std::ofstream file("results/results.csv");

  file << "x,u\n";

  for (int i = 0; i <= grid.N; i++) {
    file << grid.x[i] << "," << du.values[i] << "\n";
  }

  file.close();

  return 0;
}
