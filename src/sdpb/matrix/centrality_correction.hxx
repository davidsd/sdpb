#pragma once

#include "sdpb/matrix/Cholesky_Factor.hxx"

#include <optional>

namespace Sdpb
{
// How to change the target of a step so that this step can be longer, for one
// block. Here X = L L^T.
//
// A step is meant to bring all eigenvalues of X Y to target_mu. We look where
// they would be after a step of the trial lengths. (They are taken from the
// symmetric part of L^-1 X Y L.) Those below target_mu / 10 or above 10
// target_mu are moved to the nearer of these two ends, but down by no more
// than 10 target_mu. If L T L^-1 is this change of X Y, the result is
// X^-1 L T L^-1 = L^-T T L^-1. None if all eigenvalues are inside.
//
// This is J. Gondzio's correction for linear programs, with his numbers and
// with eigenvalues for the products x_i z_i (Multiple centrality corrections
// in a primal-dual method for linear programming, Comput. Optim. Appl. 6
// (1996), 137).
[[nodiscard]] std::optional<Matrix>
centrality_correction(const Cholesky_Factor &X_cholesky,
                      const Cholesky_Factor &Y_cholesky, const Matrix &dX,
                      const Matrix &dY, const BigFloat &target_mu,
                      const BigFloat &trial_primal_step_length,
                      const BigFloat &trial_dual_step_length);
}
