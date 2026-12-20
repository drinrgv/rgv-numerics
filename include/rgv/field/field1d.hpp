#pragma once

#include <rgv/mesh/mesh1d.hpp>

#include <functional>
#include <vector>

namespace rgv::field {

struct Field1D {
    const mesh::Mesh1D& mesh;
    std::vector<double> u;
};

Field1D createField(const mesh::Mesh1D& mesh, double value);

Field1D createField(const mesh::Mesh1D& mesh,
                    std::function<double(double)> func);

} // namespace rgv::field
