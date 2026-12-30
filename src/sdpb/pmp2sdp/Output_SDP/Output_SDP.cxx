#include "Output_SDP.hxx"

#include "../Pmp2sdp_Parameters.hxx"
#include "../Reused_SDP.hxx"
#include "../truncate_precision.hxx"
#include "convert_blocks.hxx"
#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"

#include "sdpb/sdpb_util/Problem_Record.hxx"
#include <sstream>
#include <algorithm>
#include <cmath>

namespace Sdpb
{
namespace
{
// Include even the low limbs GMP keeps beyond the requested precision.
// They can change a block when two nearly equal terms cancel.
std::string hash_normalization(const std::optional<std::vector<BigFloat>> &n)
{
  if(!n)
    return "none";
  std::stringstream text;
  for(const auto &x : *n)
    {
      const BigFloat exact(x, x.NumLimbs() * GMP_NUMB_BITS);
      mp_exp_t exponent = 0;
      text << exact.gmp_float.get_str(exponent, 16) << 'p' << exponent << ';';
    }
  return record_hash(text);
}

// Estimate the relative loss in a - b from the larger term. During
// elimination a zero may be an exact relation in the input.
double digits_lost_in_difference(const BigFloat &a, const BigFloat &b)
{
  if(a.Sign() == 0 || a.Sign() != b.Sign())
    return 0;
  const BigFloat difference = a - b;
  if(difference.Sign() == 0)
    return 0;
  return (std::max(log2_abs(a), log2_abs(b)) - log2_abs(difference))
         * std::log10(2.0);
}

// When the normalization eliminates component m, each remaining entry
// becomes v_i - n_i (v_m / n_m). Only overlapping nonzero terms can
// cancel. The same formula holds for coefficients and sampled values.
double
digits_lost_in_normalization(const Polynomial_Vector_Matrix &matrix,
                             const std::vector<BigFloat> &n, const size_t m)
{
  double lost = 0;
  for(size_t c = 0; c < matrix.polynomials.Width(); ++c)
    for(size_t r = 0; r <= c; ++r)
      {
        const auto values
          = [&](const size_t i) -> const std::vector<BigFloat> & {
          return matrix.is_sampled()
                   ? matrix.sampled_values.value()(r, c).at(i)
                   : matrix.polynomials(r, c).at(i).coefficients;
        };
        auto constant = values(m);
        if(constant.empty())
          continue;
        for(auto &x : constant)
          x /= n.at(m);
        for(size_t i = 0; i < n.size(); ++i)
          if(i != m && n.at(i).Sign() != 0)
            {
              const auto &v = values(i);
              for(size_t k = 0; k < std::min(v.size(), constant.size()); ++k)
                lost = std::max(lost, digits_lost_in_difference(
                                        v[k], n.at(i) * constant[k]));
            }
      }
  return lost;
}

void check_normalization_precision(const Polynomial_Matrix_Program &pmp,
                                   const Output_SDP &sdp,
                                   const Pmp2sdp_Parameters &parameters)
{
  if(!parameters.pmp_precision.has_value()
     || !is_nontrivial(pmp.normalization))
    return;
  const auto &n = pmp.normalization.value();
  const auto m = sdp.eliminated_component;
  double objective_loss = 0;
  for(size_t i = 0; i < n.size(); ++i)
    if(i != m)
      objective_loss = std::max(
        objective_loss, digits_lost_in_difference(
                          pmp.objective.at(i), n.at(i) * sdp.objective_const));
  parameters.check_pmp_precision(objective_loss, "normalizing the objective");
}
}

void Output_SDP::check_block_precision(
  const Polynomial_Matrix_Program &pmp, const size_t first,
  const Pmp2sdp_Parameters &parameters) const
{
  if(!parameters.pmp_precision || !is_nontrivial(pmp.normalization))
    return;
  for(size_t i = first; i < pmp.matrices.size(); ++i)
    parameters.check_pmp_precision(
      digits_lost_in_normalization(pmp.matrices[i], *pmp.normalization,
                                   eliminated_component),
      "normalizing block "
        + std::to_string(pmp.matrix_index_local_to_global.at(i)));
}

namespace
{
void truncate_objective(Output_SDP &sdp, const mp_bitcnt_t precision)
{
  truncate_precision(sdp.objective_const, precision);
  truncate_precision(sdp.dual_objective_b, precision);
  if(sdp.normalization.has_value())
    truncate_precision(sdp.normalization.value(), precision);
}

// Keep every limb of both inputs in the cross products. Rounding them
// could mistake a small nonconstant objective for a constant one.
BigFloat exact_product(const BigFloat &x, const BigFloat &y)
{
  BigFloat result(0, (x.NumLimbs() + y.NumLimbs()) * GMP_NUMB_BITS);
  result.gmp_float = x.gmp_float * y.gmp_float;
  return result;
}

void validate(const Output_SDP &sdp)
{
  SDPB_ASSERT(sdp.num_blocks > 0);
  SDPB_ASSERT(
    sdp.dual_constraint_groups.size() <= sdp.num_blocks,
    "sdp.dual_constraint_groups.size()=", sdp.dual_constraint_groups.size(),
    " should not exceed sdp.num_blocks=", sdp.num_blocks);
  for(const auto &group : sdp.dual_constraint_groups)
    {
      SDPB_ASSERT(group.block_index < sdp.num_blocks,
             "group.block_index=", group.block_index,
             " should be less than sdp.num_blocks=", sdp.num_blocks);
    }
  // TODO: we should also check that block indices from all ranks
  // are unique and cover [0, num_blocks) range.
  // read_polynomial_matrix_program() checks this for the PMPs it reads;
  // write_sdp() doesn't (a missing block makes it hang).
}
}

bool is_constant_objective(const std::vector<BigFloat> &a,
                           const std::vector<BigFloat> &n, const size_t m)
{
  for(size_t i = 0; i < n.size(); ++i)
    if(i != m && exact_product(a.at(i), n[m]) != exact_product(n[i], a[m]))
      return false;
  return true;
}

Output_SDP
Output_SDP::header(const Polynomial_Matrix_Program &pmp,
                   const std::vector<std::string> &command_arguments)
{
  return Output_SDP(pmp, command_arguments);
}

Output_SDP::Output_SDP(const Polynomial_Matrix_Program &pmp,
                       const std::vector<std::string> &command_arguments)
    : normalization(pmp.normalization),
      num_blocks(pmp.num_matrices),
      command_arguments(command_arguments)
{
  dual_objective_b.reserve(pmp.objective.size() - 1);
  if(!is_nontrivial(normalization))
    {
      // b_0 = a_0
      objective_const = pmp.objective.at(0);
      // b_i = a_i
      dual_objective_b.assign(pmp.objective.begin() + 1, pmp.objective.end());
      return;
    }

  const auto max_index = max_normalization_index(normalization.value());
  eliminated_component = max_index;
  // (a_{max_index} / n_{max_index}) goes to b_0 = objective_const
  objective_const
    = pmp.objective.at(max_index) / normalization.value().at(max_index);
  if(objective_const.Sign() != 0
     && is_constant_objective(pmp.objective, *normalization, max_index))
    {
      dual_objective_b.assign(pmp.objective.size() - 1, BigFloat(0));
      return;
    }
  // other a_i are translated to b_1..b_N = dual_objective_b
  for(size_t index = 0; index < normalization.value().size(); ++index)
    {
      if(index != max_index)
        {
          dual_objective_b.push_back(pmp.objective.at(index)
                                     - normalization.value().at(index)
                                         * objective_const);
        }
    }
}

Output_SDP::Output_SDP(const Polynomial_Matrix_Program &pmp,
                       const std::vector<std::string> &command_arguments,
                       Timers &timers)
    : Output_SDP(pmp, command_arguments)
{
  dual_constraint_groups.reserve(pmp.matrices.size());
  constexpr size_t num_threads = 1;
  convert_blocks(
    pmp, is_nontrivial(normalization) ? &normalization.value() : nullptr,
    num_threads, timers, [this](size_t, Dual_Constraint_Group &&group) {
      dual_constraint_groups.push_back(std::move(group));
    });
  validate(*this);
}

Output_SDP::Output_SDP(const Polynomial_Matrix_Program &pmp,
                       const Pmp2sdp_Parameters &parameters,
                       const Reused_SDP *reuse)
    : Output_SDP(pmp, parameters.command_arguments)
{
  has_working_basis = parameters.has_working_basis();
  settings.emplace(parameters);
  check_normalization_precision(pmp, *this, parameters);
  check_block_precision(pmp, 0, parameters);
  normalization_hash = hash_normalization(pmp.normalization);
  truncate_objective(*this, parameters.precision);
  if(reuse != nullptr)
    reuse->check_normalization_and_objective(normalization_hash, normalization,
                                             eliminated_component,
                                             dual_objective_b.size());
}
}
