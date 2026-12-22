#include <rgv/fem/lagrange1d.hpp>
#include <rgv/math/gauss_legendre.hpp>

namespace rgv::fem {
double referenceNode1D(std::size_t i, std::size_t p) {
  return ((2.0 * i) / p) - 1.0;
}

double lagrange1D(std::size_t i, std::size_t p, double xi) {
  double product = 1.0;

  double referenceCoordinateI = referenceNode1D(i, p);

  for (int j = 0; j <= p; j++) {
    if (i != j) {
      double referenceCoordinateJ = referenceNode1D(j, p);

      double numerator = xi - referenceCoordinateJ;
      double denominator = referenceCoordinateI - referenceCoordinateJ;

      product *= numerator / denominator;
    }
  }

  return product;
}

double lagrangeDerivative1D(std::size_t i, std::size_t p, double xi) {
  double sum = 0.0;

  double referenceCoordinateI = referenceNode1D(i, p);

  for (std::size_t k = 0; k <= p; k++) {
    if (k == i)
      continue;

    double referenceCoordinateK = referenceNode1D(k, p);

    double product = 1.0 / (referenceCoordinateI - referenceCoordinateK);

    for (std::size_t j = 0; j <= p; j++) {
      if (j != i && j != k) {
        double referenceCoordinateJ = referenceNode1D(j, p);

        double numerator = xi - referenceCoordinateJ;
        double denominator = referenceCoordinateI - referenceCoordinateJ;

        product *= numerator / denominator;
      }
    }

    sum += product;
  }

  return sum;
}

std::vector<std::vector<double>> referenceStiffness1D(std::size_t p) {
  std::vector<std::vector<double>> K(p + 1, std::vector<double>(p + 1, 0.0));

  for (std::size_t i = 0; i <= p; i++) {
    for (std::size_t j = 0; j <= p; j++) {
      auto product = [i, j, p](double xi) {
        return (lagrangeDerivative1D(i, p, xi) *
                lagrangeDerivative1D(j, p, xi));
      };

      K[i][j] = rgv::math::integrate(product, p);
    }
  }

  return K;
}

double jacobian1D(double x1, double x2) { return (x2 - x1) / 2.0; }

std::vector<std::vector<double>> elementStiffness1D(std::size_t p, double x1,
                                                    double x2) {
  std::vector<std::vector<double>> K = referenceStiffness1D(p);

  for (std::size_t i = 0; i <= p; i++) {
    for (std::size_t j = 0; j <= p; j++) {
      K[i][j] *= (1 / jacobian1D(x1, x2));
    }
  }

  return K;
}

double mapToPhysical1D(double xi, double x1, double x2) {
  return ((1.0-xi)/2.0)*x1 + (((1.0+xi)/2.0)*x2);
}

void applyDirichlet(std::vector<std::vector<double>> &K, std::vector<double> &F, std::size_t node, double value) {
  std::size_t n = F.size();

  for (std::size_t i = 0; i < n; i++) {
    F[i] = F[i] - (K[i][node] * value);

    K[node][i] = 0.0;
    K[i][node] = 0.0;
  }

  K[node][node] = 1.0;
  F[node] = value;
}

double evaluateSolution1D(const rgv::mesh::Element1D &element, const std::vector<double> u, double xi) {
  double uh = 0.0;

  std::size_t p = element.degree();

  for (std::size_t i = 0; i <= p; ++i) {

    // Retrieve the global node index I
    std::size_t I = element.nodeIDs[i];

    // Evaluate the shape function Ni
    double Ni = rgv::fem::lagrange1D(i, p, xi);

    // Accumulate the contribution to uh
    uh += u[I] * Ni;
  }

  return uh;
}
} // namespace rgv::fem
