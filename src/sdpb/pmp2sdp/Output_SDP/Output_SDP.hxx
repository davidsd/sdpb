#pragma once

#include "../Block_Settings.hxx"
#include "../Dual_Constraint_Group.hxx"
#include "../Dual_Constraint_Group/scale_degree_0_blocks.hxx"
#include "sdpb/pmp/Polynomial_Matrix_Program.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include <boost/noncopyable.hpp>

namespace Sdpb
{
struct Reused_SDP;
struct Pmp2sdp_Parameters;

// Data to be written to sdp directory
// see eq. (2.2) in SDPB Manual
struct Output_SDP : boost::noncopyable
{
  // objective_const and dual_objective_b are copied across all processes
  // b_0
  BigFloat objective_const;
  // b_1..b_N
  std::vector<BigFloat> dual_objective_b;
  // n_0..n_N
  std::optional<std::vector<BigFloat>> normalization;
  // The component of the functional that the normalization eliminates, i.e. the
  // one that has no b_i. It is the largest |n_k| at the precision of the
  // conversion, and can be another one after rounding.
  size_t eliminated_component = 0;
  // Total number of blocks for all processes
  size_t num_blocks = 0;
  // Each dual constraint group is written to  block_info_XXX.json and block_data_XXX.bin.
  // NB: if there are several processes, each of them owns only some of the blocks.
  std::vector<Dual_Constraint_Group> dual_constraint_groups;
  // Command-line arguments
  std::vector<std::string> command_arguments;
  // None if the SDP isn't written by pmp2sdp()
  std::optional<Block_Settings> settings;
  // The normalization used in converting blocks, before rounding for output.
  std::string normalization_hash;

  // For an SDP written at encoding points, the same on every rank:
  // the exponents of SDPB's start, one for each block
  // (compute_initial_scale_log2.hxx)
  std::vector<int64_t> initial_scale_log2;
  // What the scales of the blocks of degree 0 were made from
  std::optional<Encoding_Scale> encoding_scale;
  // Written with --workingBasisPrecision or --workingBasisFrom
  bool has_working_basis = false;
  // How the points were chosen, and a hash of the working basis, if there is
  // one (Problem_Record.hxx)
  std::string points = "samplePoints";
  std::string working_basis_hash;

  // For block-by-block conversion. Check and round the objective and
  // normalization before writing any blocks.
  Output_SDP(const Polynomial_Matrix_Program &pmp,
             const Pmp2sdp_Parameters &parameters, const Reused_SDP *reuse);

  // Check the newly read matrices against the unrounded normalization.
  void
  check_block_precision(const Polynomial_Matrix_Program &pmp, size_t first,
                        const Pmp2sdp_Parameters &parameters) const;

  // Header only, for a streaming conversion. Collective.
  static Output_SDP header(const Polynomial_Matrix_Program &pmp,
                           const std::vector<std::string> &command_arguments);
  // Convert the blocks as well. Collective.
  Output_SDP(const Polynomial_Matrix_Program &pmp,
             const std::vector<std::string> &command_arguments,
             Timers &timers);

private:
  Output_SDP(const Polynomial_Matrix_Program &pmp,
             const std::vector<std::string> &command_arguments);
};
}
