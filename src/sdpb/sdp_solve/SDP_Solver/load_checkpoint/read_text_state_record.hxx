#pragma once

#include "sdpb/sdpb_util/Problem_Record.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>
#include <optional>

namespace Sdpb
{
// The record of the state whose text files are in this directory. No record if
// the state comes from an older SDPB or from SDPA mode, or if there is none.
// Throws if the files are not a complete state, see begin_text_state().
inline std::optional<Problem_Record>
read_text_state_record(const std::filesystem::path &directory)
{
  const auto path = directory / "problem.json";
  if(!exists(path))
    return std::nullopt;
  const auto record = read_problem_record(path);
  SDPB_ASSERT(record.has_value(), "The text files in ", directory,
              " are not a complete state: the last run that wrote them was "
              "stopped, or its --writeSolution didn't have all of x, y, X "
              "and Y (in SDPA mode x, X and Y).");
  return record;
}
}
