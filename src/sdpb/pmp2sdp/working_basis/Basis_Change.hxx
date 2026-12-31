#pragma once

#include "Working_Basis_Maker.hxx"
#include "../Pmp2sdp_Parameters.hxx"
#include "sdpb/pmp/Polynomial_Matrix_Program.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <variant>
#include <vector>

// The change of a program from its original basis to a working basis
// (Working_Basis.hxx), with pmp2sdp --workingBasisPrecision or
// --workingBasisFrom, and the files that say how to undo it.
//
// The SDP's directory has a directory frame/ with
//   basis.txt           the basis T (Working_Basis.hxx)
//   normalization.json  the program's own normalization, with which a
//                       solution is taken back to its own functional
//   frame.json          how the working basis was made
//   DONE                written last

namespace Sdpb
{
struct Reused_SDP;

// The working basis of another SDP (--workingBasisFrom)
struct Given_Working_Basis
{
  std::filesystem::path sdp;
  std::filesystem::path basis_file;
  std::string matrix_hash;
  mp_bitcnt_t Q_precision = 0;
};
// Throws if the SDP has no working basis, or not the required Q_precision
Given_Working_Basis
read_given_working_basis(const Working_Basis_Of_SDP &parameters,
                         const Reused_SDP *reuse);

struct Made_Working_Basis
{
  mp_bitcnt_t Q_precision;
  Working_Basis_Report report;
  // The start of each block, if the working basis was made for this SDP
  // (compute_initial_scale_log2.hxx): it is that of the program's own columns,
  // since a change of basis does not move the start
  std::optional<std::vector<int64_t>> initial_scale_log2;
};

struct Basis_Change
{
  using Source = std::variant<Made_Working_Basis, Given_Working_Basis>;
  Source source;
  [[nodiscard]] mp_bitcnt_t Q_precision() const
  {
    return std::visit([](const auto &basis) { return basis.Q_precision; },
                      source);
  }
  // The file of T, in a temporary directory
  std::filesystem::path basis_file;
  bool normalization_omitted = false;
  // The program's own normalization
  std::vector<BigFloat> normalization;
  // The component of the program's own functional that its normalization
  // eliminates (Output_SDP)
  size_t eliminated_component = 0;
  // The names of the program's input files
  std::vector<std::string> parts;
  // Decimal digits that cancelled in the change of basis
  double digits_lost = 0;
  // When a block is linked into an update we need its contribution to the
  // maximum, and the scale that a full --workingBasisFrom would compute
  // *after* the change of basis. A cold start instead uses the scale from
  // before it.
  std::vector<double> block_digits_lost;
  std::vector<int64_t> converted_scale_log2;
};

// Where change_to_working_basis() keeps the basis until the SDP is written. It
// clears the directory first.
std::filesystem::path
temporary_basis_directory(const std::filesystem::path &output_path);

// Makes the program's working basis, or takes the given one, and writes the
// program in it. The program's encoding points must be set. Collective.
//
// Changes the encoding scalings too, and sets encoding_scaling_factors where
// it does: for a feasibility problem to those of
// balance_encoding_scalings.hxx, and for a given working basis to those of its
// SDP, so that SDPB can start from that SDP's iterate, which refers to its
// bilinear bases.
Basis_Change
change_to_working_basis(Polynomial_Matrix_Program &pmp,
                        const Pmp2sdp_Parameters &parameters,
                        const std::optional<Given_Working_Basis> &given_basis,
                        const Reused_SDP *reuse, size_t num_threads,
                        Timers &timers);

// Rank 0: writes the working basis's files to an SDP directory that has all
// others
void write_working_basis_files(const std::filesystem::path &sdp,
                               const Basis_Change &basis_change);
// Removes the temporary directory. Collective.
void remove_temporary_files(const Basis_Change &basis_change);
}
