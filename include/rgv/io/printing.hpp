#pragma once

#include <rgv/math/types.hpp>
#include <rgv/mesh/mesh1d.hpp>

namespace rgv::io {
void printVector(const math::Vector &v);
void printMatrix(const math::Matrix &A);

void printSystem(const math::Matrix &A, const math::Vector &v);

void printMesh(); // Node coordinates and connectivity
void printSolution(const math::Vector &coordinates,
                   const math::Vector &solution);
void printMeshInfo();   // Number of nodes, elements and domain
void printMatrixInfo(); // Dimensions and number of nonzero entries
} // namespace rgv::io
