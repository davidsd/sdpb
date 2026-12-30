#pragma once

#include <rapidjson/document.h>

#include <cstdint>
#include <filesystem>
#include <istream>
#include <optional>
#include <string>
#include <vector>

namespace Sdpb
{
// What the numbers of a solver's state (x, X, y, Y) refer to: the blocks in
// their order, the points of their rows, the basis of y and the scales.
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
    // The label that the input gives to the matrix. Empty if it gives none.
    // Several matrices can have the same
    std::string label;
    // The input file, without its directory, and the matrix's position in it
    std::string file;
    size_t position = 0;

    size_t dim = 0;
    size_t num_points = 0;
    // The rows of a block of degree 0 are multiplied by 2^-scale_log2.
    // For other blocks 0: initial_scale_log2 in control.json only says where
    // SDPB starts, and no state depends on it.
    int64_t scale_log2 = 0;
    // Of startMeasureFactors in pmp_info.json. Empty if there are none. For a
    // block on an interval in a working basis at encoding points: of its
    // sampleScalings there. In JSON "start_measure"
    std::string start_measure_hash;
    // Closed interval and coefficient convention, absent on the half-line.
    std::optional<std::string> domain = std::nullopt;
  };

  std::vector<Block> blocks;
  // How the points of the SDP's rows were chosen
  std::string points;
  // Of the working basis (sdp_solve/SDP/SDP_Working_Basis.hxx). Empty if y is in
  // the original basis. In JSON "frame"
  std::string working_basis_hash;
  // The component of the functional that the normalization determines, and y
  // leaves out
  std::optional<size_t> eliminated;
  // Of a saved state: the SDP that it was computed with. Not compared
  std::string sdp;
};

// Identifiers written by the converter, 16 hexadecimal digits.
std::string record_hash(std::istream &input);
std::string hash_of_file(const std::filesystem::path &path);

// The record as a JSON object
[[nodiscard]] std::string to_json(const Problem_Record &record);

// The member "problem" of a JSON object. No record if there is none, as in
// files of older programs, or if it is null. Throws if it can't be read.
[[nodiscard]] std::optional<Problem_Record>
read_problem_record(const rapidjson::Value &object);
[[nodiscard]] std::optional<Problem_Record>
read_problem_record(const std::filesystem::path &json_file);

// For control.json only. The recorded basis must agree with the block
// settings and the directory, even when no change of basis was requested.
[[nodiscard]] std::optional<Problem_Record>
read_sdp_problem_record(const rapidjson::Value &control,
                        const std::filesystem::path &sdp);

// The first thing that keeps the state from being used for the SDP, with both
// values. Blocks are told apart by their labels and files as far as that is
// possible: the same matrices in another order are a difference.
// The scales are not one, since a state can be changed to another scale.
[[nodiscard]] std::optional<std::string>
find_difference(const Problem_Record &state, const Problem_Record &sdp);

// Whether a block comes from another file or position than the state's block,
// and has no label of its own, so that nothing shows that they are the same
// constraint
[[nodiscard]] bool
has_other_files(const Problem_Record &state, const Problem_Record &sdp);
}
