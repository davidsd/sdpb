#include "Direction_Error.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <algorithm>
#include <cmath>

namespace Sdpb
{
namespace
{
// For x > 0, also where x is out of range for a double
double log2(const BigFloat &x)
{
  long exponent;
  const double mantissa = mpf_get_d_2exp(&exponent, x.gmp_float.get_mpf_t());
  return std::log2(mantissa) + exponent;
}
}

double Direction_Error::right_bits(const BigFloat &size_squared) const
{
  const double max_bits = gmp::Precision();
  const BigFloat error_squared = primal_squared + dual_squared;
  if(error_squared <= BigFloat(0))
    return max_bits;
  return std::min(max_bits, (log2(size_squared) - log2(error_squared)) / 2);
}

void print_direction_error(const Direction_Error &error,
                           const std::optional<int64_t> estimated_bits,
                           const BigFloat &Tr_XY, const size_t total_psd_rows,
                           const BigFloat &primal_step_length,
                           const BigFloat &dual_step_length,
                           const Solver_Parameters &parameters,
                           const Verbosity verbosity)
{
  if(verbosity < Verbosity::debug || mpi::Rank() != 0)
    return;
  const auto bits = [&](const BigFloat &primal, const BigFloat &dual) {
    return Direction_Error{primal, dual, 0, 0}.right_bits(Tr_XY);
  };
  // What the step adds to the largest entry of a residue
  const auto entry = [](const BigFloat &residue, const BigFloat &step_length,
                        const BigFloat &threshold) {
    return BuildString(double(residue * step_length), " (threshold ",
                       double(threshold), ")");
  };
  // An eigenvalue of X Y is about Tr(X Y) / total_psd_rows
  Output("Right bits of the search direction: at most ",
         error.right_bits(Tr_XY),
         estimated_bits ? BuildString(" (estimated ", *estimated_bits, ")")
                        : " (full precision)",
         ", from the primal equations ", bits(error.primal_squared, 0),
         ", from the dual equations ", bits(0, error.dual_squared),
         "; relative to an average eigenvalue ",
         error.right_bits(Tr_XY / total_psd_rows),
         ". Largest residues left by the direction: primal ",
         entry(error.max_primal_residue, primal_step_length,
               parameters.primal_error_threshold),
         ", dual ",
         entry(error.max_dual_residue, dual_step_length,
               parameters.dual_error_threshold));
}
}
