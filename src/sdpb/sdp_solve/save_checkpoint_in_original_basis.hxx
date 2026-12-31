#pragma once

#include "SDP.hxx"
#include "to_original_basis.hxx"
#include "SDP_Solver/Solver_State.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <boost/property_tree/ptree.hpp>

#include <optional>

namespace Sdpb
{
// For an SDP with a working basis: writes a checkpoint into the folder home/ of
// `checkpoint` for the program as it was given to pmp2sdp. It undoes two
// changes that pmp2sdp has made:
// - y is taken to the original basis (original, see to_original_basis());
// - x, X and Y are rescaled as if the sample points had their own weights
//   again. pmp2sdp multiplies them by "startMeasureFactors" in pmp_info.json,
//   for a better starting point.
// The SDP must have the factors (SDP_Working_Basis::encoding_scaling_factors).
// Collective, after the checkpoint and solution in the working basis have been
// written. Only rank zero has `original`. Throws on all processes.
void save_checkpoint_in_original_basis(
  const std::filesystem::path &checkpoint, const Solver_State &state,
  const SDP &sdp, const Block_Info &block_info,
  const std::optional<Original_Functional> &original, Verbosity verbosity,
  const boost::property_tree::ptree &parameters);
}
