#include <rgv/field/field1d.hpp>

namespace rgv::field {

Field1D createField(const mesh::Mesh1D& mesh, double value) {
    return {mesh, std::vector<double>(mesh.nodes.size(), value)};
}

Field1D createField(const mesh::Mesh1D& mesh,
                    std::function<double(double)> func) {
    Field1D field = createField(mesh, 0.0);

    for (std::size_t i = 0; i < field.u.size(); ++i) {
        field.u[i] = func(mesh.nodes[i].x);
    }

    return field;
}

} // namespace rgv::field
