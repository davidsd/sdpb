#pragma once

#include <rapidjson/document.h>

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace Sdpb
{
// What the numbers of a solver's state (x, X, y, Y) refer to: the blocks in
// their order, their dimensions and the component left out of y.
//
// pmp2sdp writes it to control.json. SDPB copies it to every state that it
// saves, and compares it with that of the SDP when it loads one. All these
// files have it as their member "problem".
//
// It doesn't have the coefficients: a state can start the solver at a
// neighboring point of a scan.
struct Problem_Record
{
  struct Block
  {
    // The input file, without its directory, and the matrix's position in it
    std::string file;
    size_t position = 0;

    size_t dim = 0;
    size_t num_points = 0;
    std::string label;
  };

  std::vector<Block> blocks;
  // The component of the functional that the normalization determines, and y
  // leaves out
  std::optional<size_t> eliminated;
  // Of a saved state: the SDP that it was computed with. Not compared
  std::string sdp;
};

// The record as a JSON object
[[nodiscard]] std::string to_json(const Problem_Record &record);

// The member "problem" of a JSON object. No record if there is none, as in
// files of older programs, or if it is null. Throws if it can't be read.
[[nodiscard]] std::optional<Problem_Record>
read_problem_record(const rapidjson::Value &object);
[[nodiscard]] std::optional<Problem_Record>
read_problem_record(const std::filesystem::path &json_file);

// The first thing that keeps the state from being used for the SDP, with both
// values. A permutation of the same input files is a difference.
[[nodiscard]] std::optional<std::string>
find_difference(const Problem_Record &state, const Problem_Record &sdp);

// Whether a block comes from another file or position than the state's block,
// so it cannot be identified from the record.
[[nodiscard]] bool
has_other_files(const Problem_Record &state, const Problem_Record &sdp);
}
