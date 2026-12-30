#pragma once

#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdp_solve/SDP_Solver/Solver_State.hxx"

namespace Sdpb
{
// Collective. Compare the objectives and residues with the saved solve.
void check_solution(const std::filesystem::path &path, const Block_Info &info,
                    const SDP &sdp, const Solver_State &state,
                    bool linear_only, Timers &timers);

// The factors at one saved optimum, shared by all perturbations.
// Construction and destruction are collective.
struct Schur_Factors
{
  Schur_Complement_Cholesky schur_complement_cholesky;
  Block_Matrix schur_off_diagonal;
  Q_Cholesky Q;

  Schur_Factors(const Environment &env, const Block_Info &block_info,
                const SDP &sdp, Solver_State &state, Timers &timers,
                Verbosity verbosity);
};

struct Approx_Objective
{
  BigFloat objective, d_objective;
  std::optional<BigFloat> dd_objective;

  // Collective. Without factors only the first variation is computed.
  Approx_Objective(const SDP &sdp, const SDP &new_sdp,
                   const Solver_State &state,
                   const std::optional<Schur_Factors> &factors);
};
}
