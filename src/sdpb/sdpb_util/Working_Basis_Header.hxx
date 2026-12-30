#pragma once

#include "assert.hxx"

#include <algorithm>
#include <charconv>
#include <utility>
#include <vector>
#include <cstddef>
#include <istream>
#include <ostream>
#include <string>

namespace Sdpb
{
// The start of the file with a working basis. pmp2sdp writes and reads the
// whole file (pmp2sdp/working_basis/Working_Basis.hxx describes it), sdpb reads
// it a few columns at a time (sdp_solve/to_original_basis.cxx).
struct Working_Basis_Header
{
  size_t num_columns = 0;
  double expected_digits_lost = 0;
};

namespace working_basis_file
{
inline const std::string name = "functional_basis";
constexpr int version = 2;
}

inline std::ostream &
operator<<(std::ostream &output, const Working_Basis_Header &header)
{
  return output << working_basis_file::name << " "
                << working_basis_file::version << "\n"
                << header.num_columns << " " << header.expected_digits_lost
                << "\n";
}

// source: where the input comes from, for the error message
inline Working_Basis_Header
read_working_basis_header(std::istream &input, const std::string &source)
{
  using namespace working_basis_file;
  std::string file_name;
  int file_version = 0;
  Working_Basis_Header result;
  input >> file_name >> file_version >> result.num_columns
    >> result.expected_digits_lost;
  SDPB_ASSERT(input && file_name == name && file_version == version
                && result.num_columns > 0,
              "Expected ", name, " ", version,
              " <number of columns> <expected digits lost> at the start of ",
              source);
  result.expected_digits_lost = std::max(0.0, result.expected_digits_lost);
  return result;
}

// Both conversion and recovery read the same sparse columns. Recovery
// can defer the conversion of the entries and run it in parallel.
inline std::pair<std::string, int> split_basis_entry(const std::string &text)
{
  const auto p = text.find('p');
  SDPB_ASSERT(p != std::string::npos && p > 0,
              "Missing exponent in basis entry");
  const auto end = text.data() + text.size();
  int exponent;
  const auto parsed = std::from_chars(text.data() + p + 1, end, exponent);
  SDPB_ASSERT(parsed.ec == std::errc{} && parsed.ptr == end,
              "Invalid exponent in basis entry");
  const auto mantissa = text.substr(0, p);
  const size_t start = mantissa.front() == '-' ? 1 : 0;
  SDPB_ASSERT(start < mantissa.size()
                && mantissa.find_first_not_of("0123456789", start)
                     == std::string::npos,
              "Invalid mantissa in basis entry");
  return {mantissa, exponent};
}

template <class Visitor>
size_t
read_basis_column(std::istream &basis, size_t column,
                  std::vector<size_t> &last_column, const Visitor &visit)
{
  const auto size = last_column.size();
  size_t index, count;
  SDPB_ASSERT((basis >> index >> count) && index == column && count > 0
                && count <= size,
              "Invalid basis column ", column);
  for(size_t entry = 0; entry < count; ++entry)
    {
      size_t row;
      std::string value;
      SDPB_ASSERT((basis >> row >> value) && row < size
                    && last_column[row] != column,
                  "Invalid basis entry in column ", column);
      last_column[row] = column;
      visit(row, std::move(value));
    }
  return count;
}

inline void require_end_of_basis(std::istream &basis)
{
  basis >> std::ws;
  SDPB_ASSERT(basis.eof() && !basis.bad(), "Excess or unreadable basis data");
}
}
