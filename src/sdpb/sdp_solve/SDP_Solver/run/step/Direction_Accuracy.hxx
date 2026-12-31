#pragma once

#include "sdpb/matrix/Factor_Accuracy.hxx"
#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <optional>

namespace Sdpb
{
// For Search_Direction_Precision::reduced: how many bits does P = L^-1 B need,
// and Q = P^T P, for a search direction?
//
// In L^T dx = L^-1 r + P dy a relative error of S acts on L^T dx,
// and the rounding of P acts on P dy. Either may be large compared
// to sqrt(Tr(X Y)). The first can cancel against a primal residue,
// the second against L^-1 r. SDPA mode has only the first.
//
// Which number of bits means what:
//
// Chosen
//   Search_Direction_Precision  the user's option, reduced or full
//   target_direction_bits       right bits that a direction is computed for
//   min_direction_bits          right bits that it must have
// Estimated
//   Direction_Accuracy          what the last step lost, in the factorization
//                               of Q and by cancellation
// Requested from these for a step. Without a value: all bits
//   Factor_Accuracy             for S, for P and for Q
//   Sdpa::Schur_Precision       for S and its traces, in SDPA mode
// Used
//   Inverse_Precision           words and digits for one block of S
//   Q_Cholesky::num_bits()      for Q, or for S in SDPA mode
// Measured
//   Direction_Error             what the direction leaves of its equations
//   SDP_Solver::direction_bits  the right bits that follow from it
class Direction_Accuracy
{
public:
  // Below this threshold a reduced direction is computed again with all bits.
  static constexpr int64_t min_direction_bits = 24;

  // From what the last step lost. Without a previous estimate use all bits.
  [[nodiscard]] std::optional<Factor_Accuracy> for_next_step() const;
  // Once per factorization.
  void record_lost_bits(const Q_Cholesky &Q);
  // For SDPA mode, where the direction is measured in the norm of the matrix
  // that was factored
  [[nodiscard]] bool has_enough_bits(int64_t bits) const;

  // Keep the largest cancellation over the directions of this step.
  void
  record_cancellation(const BigFloat &squared_norm, const BigFloat &Tr_XY);
  // The bits that the recorded direction should have right, for the log
  [[nodiscard]] int64_t estimated_bits(const Factor_Accuracy &accuracy) const;
  // For the bits that were measured, see Direction_Error. Otherwise the step is
  // computed again with all bits.
  [[nodiscard]] static bool is_accurate_enough(double right_bits);

private:
  // Empty before the first direction
  std::optional<int64_t> factor_loss;
  int64_t cancellation_loss = 0;
};

// Full-precision retries in one run. A retry can stop before it has a direction.
struct Repeated_Steps
{
  int64_t total = 0;
  int64_t below_minimum = 0;
};
}
