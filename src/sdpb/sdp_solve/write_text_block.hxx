#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace Sdpb
{
// All digits that a number at the current precision determines, and one more.
// GMP doesn't write all digits needed to read back the same number.
inline std::string to_text(const BigFloat &value)
{
  std::ostringstream os;
  os.precision(std::streamsize(gmp::Precision() * std::log10(2.0)) + 1);
  os << value;
  return os.str();
}

// "<height> <width>", then the elements, row by row, one on each line.
// Inverse of read_text_block().
inline void
write_text_block(const Matrix &block, const std::filesystem::path &path)
{
  if(path.has_parent_path())
    std::filesystem::create_directories(path.parent_path());
  std::ofstream stream(path);
  stream << block.Height() << " " << block.Width() << "\n";
  for(int64_t row = 0; row < block.Height(); ++row)
    for(int64_t column = 0; column < block.Width(); ++column)
      stream << to_text(block.Get(row, column)) << "\n";
  stream.close();
  SDPB_ASSERT(stream.good(), "Error when writing to: ", path);
}
}
