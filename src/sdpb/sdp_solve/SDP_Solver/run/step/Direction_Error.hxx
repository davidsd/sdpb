#pragma once

#include "sdpb/sdp_solve/Solver_Parameters.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <cstddef>
#include <cstdint>
#include <optional>

namespace Sdpb
{
// How wrong a search direction is, measured with all bits from the linear
// equations that it should solve:
//
//   B^T dx = p,    Tr(A_* dY) + B dy = d
//
// With delta_p and delta_d for what the direction leaves of p and d, and delta
// for its difference from the exact one,
//
//   delta_p = B^T delta_dx,    L^{-1} delta_d = P delta_dy - L^T delta_dx,
//
// where S = L L^T, P = L^{-1} B, Q = P^T P. So
//
//   |L^T delta_dx|^2 <= delta_p^T Q^{-1} delta_p + |L^{-1} delta_d|^2,
//
// and |P delta_dy| is at most the sum of the two square roots. For a step to
// the boundary |L^T dx|^2 is about Tr(X Y), see Direction_Accuracy. An error of
// Q shows only in the first term, one of S or L only in the second.
//
// Direction_Accuracy predicts the error from the bits that were used and
// estimates of what is lost. This doesn't use any of them, so it also finds a
// loss that nobody thought of.
//
// S and Q aren't kept, so their norms come from the factors that are being
// tested. Rounding can make a small eigenvalue of S or Q too large, and an
// error in this direction then looks too small. For Q, compute_direction_error()
// removes most of this. For S, an eigenvalue that is too large by k bits
// hides at most k/2 bits of the error. One that is too small makes the error
// look larger, which is safe. So read right_bits() as an upper limit. It is
// exact if the factors have more digits than they lose.
//
// It doesn't see an error in R, the right-hand side of the equation
// X dY + dX Y = R for the centering. For the corrector, R contains the
// predictor's direction. Such an error can cost steps. It can't spoil the
// constraints or an answer, since R isn't in the equations above.
struct Direction_Error
{
  // The two terms, or less if the factors are wrong, see above.
  // In SDPA mode dX is computed from dx and there is no dy, so the first is
  // zero.
  BigFloat primal_squared, dual_squared;
  // The largest entries of delta_p and delta_d. A small error in the norm above
  // can still leave an entry above the threshold for the residues, which the
  // next steps or refine_point.hxx have to remove.
  BigFloat max_primal_residue, max_dual_residue;

  // The direction has at most so many right bits, relative to
  // sqrt(size_squared). Never more than the working precision.
  [[nodiscard]] double right_bits(const BigFloat &size_squared) const;
};

// One line at Verbosity::debug, on the process with rank 0.
// estimated_bits: what Direction_Accuracy expects. None with full precision
void print_direction_error(const Direction_Error &error,
                           std::optional<int64_t> estimated_bits,
                           const BigFloat &Tr_XY, size_t total_psd_rows,
                           const BigFloat &primal_step_length,
                           const BigFloat &dual_step_length,
                           const Solver_Parameters &parameters,
                           Verbosity verbosity);
}
