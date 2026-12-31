#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <vector>

namespace Sdpb
{
struct Block_Data_Parse_Result
{
  Matrix B;
  std::vector<BigFloat> c;
  Matrix bilinear_bases_even;
  Matrix bilinear_bases_odd;

  Block_Data_Parse_Result() = default;

  void clear() { *this = Block_Data_Parse_Result(); }

  // Allow move and prohibit copy

  Block_Data_Parse_Result(const Block_Data_Parse_Result &other) = delete;
  Block_Data_Parse_Result(Block_Data_Parse_Result &&other) = default;
  Block_Data_Parse_Result &operator=(const Block_Data_Parse_Result &other)
    = delete;
  Block_Data_Parse_Result &operator=(Block_Data_Parse_Result &&other)
    = default;
};
}
