#include "Direction_Accuracy.hxx"

namespace Sdpb
{
namespace
{
// A search direction needs only a few correct bits. What its errors leave in
// the residues is removed by the next steps, or by refine_point.hxx where it
// matters.
constexpr int64_t target_direction_bits = 32;

// Rounded up. For x > 0
int64_t log2_above(const BigFloat &x)
{
  long exponent;
  mpf_get_d_2exp(&exponent, x.gmp_float.get_mpf_t());
  return exponent;
}
}

std::optional<Factor_Accuracy> Direction_Accuracy::for_next_step() const
{
  if(!factor_loss)
    return std::nullopt;
  // The inverse used to form P and the substitutions with L need
  // not agree. Their difference multiplies P dy in the last solve.
  const int64_t inverse_bits = target_direction_bits + cancellation_loss;
  return Factor_Accuracy{inverse_bits, *factor_loss + inverse_bits};
}

void Direction_Accuracy::record_lost_bits(const Q_Cholesky &Q)
{
  factor_loss = Q.lost_bits();
  cancellation_loss = 0;
}

bool Direction_Accuracy::has_enough_bits(const int64_t bits) const
{
  return bits - factor_loss.value() - cancellation_loss >= min_direction_bits;
}

void Direction_Accuracy::record_cancellation(const BigFloat &squared_norm,
                                             const BigFloat &Tr_XY)
{
  if(squared_norm > Tr_XY)
    cancellation_loss = std::max(cancellation_loss,
                                 (log2_above(squared_norm / Tr_XY) + 1) / 2);
}

int64_t
Direction_Accuracy::estimated_bits(const Factor_Accuracy &accuracy) const
{
  return std::min(accuracy.S_bits, accuracy.P_bits - factor_loss.value())
         - cancellation_loss;
}

bool Direction_Accuracy::is_accurate_enough(const double right_bits)
{
  return right_bits >= min_direction_bits;
}
}
