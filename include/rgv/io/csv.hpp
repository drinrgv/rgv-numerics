#pragma once

#include <rgv/io/table.hpp>

namespace rgv::io {
void writeCSV(const std::string &filename, const Table &table);
} // namespace rgv::io
