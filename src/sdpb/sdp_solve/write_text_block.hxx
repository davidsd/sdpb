#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/make_directories.hxx"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace Sdpb
{
// A matrix can use a wider kernel than requested. Print enough significant
// digits to recover all its bits by rounding to nearest. Give GMP one extra
// limb so its own limit on the decimal conversion cannot shorten the result.
inline std::string to_text(const Matrix &block, int64_t row, int64_t column)
{
  const mp_bitcnt_t bits = GMP_NUMB_BITS * block.num_words();
  BigFloat value(0, bits + GMP_NUMB_BITS);
  block.Get(row, column, value);
  std::ostringstream os;
  os.precision(std::streamsize(std::ceil(bits * std::log10(2.0))) + 2);
  os << value;
  return os.str();
}

// "<height> <width>", then the elements, row by row, one on each line.
// Inverse of read_text_block().
inline void
write_text_block(const Matrix &block, const std::filesystem::path &path)
{
  if(path.has_parent_path())
    make_directories(path.parent_path());
  std::ofstream stream(path);
  stream << block.Height() << " " << block.Width() << "\n";
  for(int64_t row = 0; row < block.Height(); ++row)
    for(int64_t column = 0; column < block.Width(); ++column)
      stream << to_text(block, row, column) << "\n";
  stream.close();
  SDPB_ASSERT(stream.good(), "Error when writing to: ", path);
}
}
