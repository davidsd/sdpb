#include "Output_SDP.hxx"

#include "convert_blocks.hxx"
#include "sdpb/pmp/max_normalization_index.hxx"

namespace Sdpb
{
namespace
{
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
  convert_blocks(
    pmp, is_nontrivial(normalization) ? &normalization.value() : nullptr,
    timers, [this](size_t, Dual_Constraint_Group &&group) {
      dual_constraint_groups.push_back(std::move(group));
    });
  validate(*this);
}
}
