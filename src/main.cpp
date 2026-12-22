#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <rgv/fem/lagrange1d.hpp>
#include <rgv/field/field1d.hpp>
#include <rgv/math/gauss_legendre.hpp>
#include <rgv/math/linear_solver.hpp>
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

  file << std::setprecision(17);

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
  rgv::mesh::Mesh1D mesh = rgv::mesh::uniformMesh1D(0.0, 1.0, 4, 1);
  rgv::field::Field1D field =
      rgv::field::createField(mesh, [](double x) { return std::sin(x); });

  std::size_t n = mesh.nodes.size();

  std::vector<std::vector<double>> K(n, std::vector<double>(n, 0.0));

  std::vector<double> F(n, 0.0);

  auto f = [](double x) {
    constexpr double pi = std::numbers::pi;
    return pi * pi * std::sin(pi * x);
  };

  for (const auto &element : mesh.elements) {
    std::size_t p = element.degree();

    std::size_t FirstID = element.nodeIDs.front();
    std::size_t LastID = element.nodeIDs.back();

    double x1 = mesh.nodes[FirstID].x;
    double x2 = mesh.nodes[LastID].x;

    std::vector<std::vector<double>> Ke =
        rgv::fem::elementStiffness1D(p, x1, x2);

    std::vector<double> Fe = rgv::fem::elementLoad1D(p, x1, x2, f, 3);

    for (std::size_t i = 0; i <= p; i++) {
      std::size_t I = element.nodeIDs[i];

      F[I] += Fe[i];
      for (std::size_t j = 0; j <= p; ++j) {
        std::size_t J = element.nodeIDs[j];

        K[I][J] += Ke[i][j];
      }
    }
  }

  rgv::fem::applyDirichlet(K, F, 0, 0.0);
  rgv::fem::applyDirichlet(K, F, n - 1, 0.0);

  std::cout << std::fixed << std::setprecision(10);

  Table solution;

  solution.headers = {"x", "u_fem", "u_exact", "error"};

  auto u = rgv::math::gaussianElimination(K, F);

  std::size_t samples = 100;

  for (const auto &element : mesh.elements) {

    double x1 = mesh.nodes[element.nodeIDs.front()].x;
    double x2 = mesh.nodes[element.nodeIDs.back()].x;

    for (std::size_t j = 0; j <= samples; ++j) {
      if (j == 0 && !solution.data.empty()) {
        continue;
      }

      double xi = -1.0 + 2.0 * j / samples;

      double x = rgv::fem::mapToPhysical1D(xi, x1, x2);

      double uh = rgv::fem::evaluateSolution1D(element, u, xi);

      double exact = std::sin(std::numbers::pi * x);

      double error = std::abs(exact - uh);

      solution.data.push_back({x, uh, exact, error});

      std::cout << x << " " << uh << " " << exact << " " << error << '\n';
    }
  }

  std::cout << "Samples: " << solution.data.size() << '\n';

  writeCSV("./results/solution.csv", solution);

  Table nodes;

  nodes.headers = {"x", "u"};

  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    nodes.data.push_back({mesh.nodes[i].x, u[i]});
  }

  writeCSV("./results/nodes.csv", nodes);

  return 0;
}
