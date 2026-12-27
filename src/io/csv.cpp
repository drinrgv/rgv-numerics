#include <fstream>
#include <iomanip>
#include <iostream>
#include <rgv/io/table.hpp>

namespace rgv::io {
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
} // namespace rgv::io
