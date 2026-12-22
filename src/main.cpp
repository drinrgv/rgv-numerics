#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <rgv/fem/lagrange1d.hpp>
#include <rgv/field/field1d.hpp>
#include <rgv/math/gauss_legendre.hpp>
#include <rgv/mesh/generator1d.hpp>
#include <string>

struct Table {
  std::vector<std::string> headers;
  std::vector<std::vector<double>> data;
};

void writeCSV(const std::string &filename, const Table &table) {
  std::ofstream file(filename);

  if (!file) {
    std::cerr << "Failed to open file\n";
    return;
  }

  for (std::size_t i = 0; i < table.headers.size(); i++) {
    if (i > 0)
      file << ",";

    file << table.headers[i];
  }

  file << "\n";

  for (const auto &row : table.data) {
    for (std::size_t i = 0; i < row.size(); i++) {
      if (i > 0)
        file << ",";

      file << row[i];
    }

    file << "\n";
  }
}

Table sampleShapeFunctions1D(std::size_t p, std::size_t samples) {
  Table table;

  table.headers.push_back("xi");

  for (std::size_t i = 0; i <= p; i++) {
    table.headers.push_back("N" + std::to_string(i));
  }

  for (int j = 0; j <= samples; j++) {
    double xi = -1.0 + (j * (2.0 / samples));

    std::vector<double> row = {xi};

    for (std::size_t i = 0; i <= p; i++) {
      double N = rgv::fem::lagrange1D(i, p, xi);

      row.push_back(N);
    }

    table.data.push_back(row);
  }

  return table;
}

int partitionOfUnityTest(std::size_t p) {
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

void printReferenceStiffness1D(std::vector<std::vector<double>> K,
                               std::size_t p) {
  for (std::size_t i = 0; i <= p; ++i) {
    for (std::size_t j = 0; j <= p; ++j) {
      std::cout << K[i][j] << " ";
    }
    std::cout << '\n';
  }
}

int main() {
  rgv::mesh::Mesh1D mesh = rgv::mesh::uniformMesh1D(0.0, 10.0, 100);
  rgv::field::Field1D field =
      rgv::field::createField(mesh, [](double x) { return std::sin(x); });

  Table shapes = sampleShapeFunctions1D(2, 500);

  writeCSV("./results/shape.csv", shapes);

  std::size_t p = 2;

  double x1 = 0.0;
  double x2 = 0.5;

  auto f = [](double x) { return x; };

  std::vector<double> F = rgv::fem::elementLoad1D(p, x1, x2, f, 2);

  for (double value : F) {
    std::cout << value << '\n';
  }

  return 0;
}
