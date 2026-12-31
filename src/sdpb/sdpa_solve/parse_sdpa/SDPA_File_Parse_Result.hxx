#pragma once

#include "sdpb/sdpa_solve/Constraint_Matrix.hxx"
#include <map>

#include <filesystem>
#include <optional>
#include <vector>

namespace Sdpb
{
namespace Sdpa
{
struct SDPA_File_Parse_Result
{
  // Vector c_1..c_M
  std::vector<BigFloat> c_objective;

  // objectiveConst = c_0
  BigFloat objective_const;

  // If file is read by several processes,
  // each process saves only some matrices, according to should_parse_block()
  // parsed_blocks is a map: block_index -> blocks of [F_0, F_1,...F_M]
  std::map<size_t, std::vector<Constraint_Matrix>> parsed_blocks;

  SDPA_File_Parse_Result() = default;

  // Allow moving and prevent accidental copying

  SDPA_File_Parse_Result(const SDPA_File_Parse_Result &other) = delete;
  SDPA_File_Parse_Result(SDPA_File_Parse_Result &&other) noexcept = default;
  SDPA_File_Parse_Result &
  operator=(const SDPA_File_Parse_Result &other) = delete;
  SDPA_File_Parse_Result &
  operator=(SDPA_File_Parse_Result &&other) noexcept = default;
};
}
}
