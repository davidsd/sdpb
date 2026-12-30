#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "compute_initial_scale_log2.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "../Output_SDP/Output_SDP.hxx"
#include "../Reused_SDP.hxx"
#include "../working_basis/Basis_Change.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <cmath>
#include <utility>

namespace Sdpb
{
double median(std::vector<double> values)
{
  SDPB_ASSERT(!values.empty());
  std::sort(values.begin(), values.end());
  const size_t n = values.size();
  return n % 2 == 1 ? values[n / 2] : (values[n / 2 - 1] + values[n / 2]) / 2;
}

namespace
{
void include(std::optional<double> &largest_log2, const BigFloat &x)
{
  if(x.Sign() != 0)
    largest_log2 = std::max(largest_log2, std::optional(log2_abs(x)));
}

double median_log2_norm2(const Simple_Matrix<BigFloat> &basis)
{
  std::vector<double> norms;
  for(size_t k = 0; k < basis.Width(); ++k)
    {
      BigFloat norm2 = 0;
      for(size_t i = 0; i < basis.Height(); ++i)
        norm2 += basis(i, k) * basis(i, k);
      if(norm2.Sign() != 0)
        norms.push_back(log2_abs(norm2));
    }
  return norms.empty() ? 0 : median(norms);
}
}

Block_Scale block_scale(const Dual_Constraint_Group &group)
{
  Block_Scale result;
  const auto &B = group.constraint_matrix;
  result.columns.resize(B.Width() + 1);
  for(const auto &c : group.constraint_constants)
    include(result.columns.at(0), c);
  const size_t num_pairs = group.dim * (group.dim + 1) / 2;
  for(size_t column = 0; column < B.Width(); ++column)
    for(size_t pair = 0; pair < num_pairs; ++pair)
      if(const auto *samples = B.segment(pair, column))
        for(size_t k = 0; k < group.num_points; ++k)
          include(result.columns.at(column + 1), samples[k]);
  result.basis = median_log2_norm2(group.bilinear_bases[0]);
  return result;
}

int64_t compute_initial_scale_log2(const Dual_Constraint_Group &group)
{
  if(!group.scale_at_sample_points.has_value())
    return 0;
  const auto &before = group.scale_at_sample_points.value();
  const auto after = block_scale(group);
  SDPB_ASSERT_EQUAL(before.columns.size(), after.columns.size());
  std::vector<double> differences;
  for(size_t n = 0; n < after.columns.size(); ++n)
    if(before.columns[n].has_value() && after.columns[n].has_value())
      differences.push_back(before.columns[n].value()
                            - after.columns[n].value());
  if(differences.empty())
    return 0;
  const double rows = median(differences), basis = after.basis - before.basis;
  const double result = std::round(rows + basis);
  SDPB_ASSERT(std::abs(result) < 1e6,
              "The block's initial scale is out of range",
              SDPB_DEBUG_STRING(group.block_index), SDPB_DEBUG_STRING(rows),
              SDPB_DEBUG_STRING(basis));
  return static_cast<int64_t>(result);
}

std::vector<int64_t>
gather_initial_scale_log2(std::vector<int64_t> initial_scale_log2,
                          const mpi::Comm &comm)
{
  MPI_Allreduce(MPI_IN_PLACE, initial_scale_log2.data(),
                mpi_count(initial_scale_log2.size()), MPI_INT64_T, MPI_SUM,
                comm.comm);
  return initial_scale_log2;
}

namespace
{
// The exponents of SDPB's start for all blocks
std::vector<int64_t>
combine_initial_scale_log2(const std::vector<int64_t> &converted_scale_log2,
                           const Polynomial_Matrix_Program &pmp,
                           const Reused_SDP *reuse,
                           const Basis_Change *basis_change)
{
  auto result = converted_scale_log2;
  if(reuse != nullptr)
    reuse->copy_initial_scale_log2(result);
  const auto *made = basis_change
                       ? std::get_if<Made_Working_Basis>(&basis_change->source)
                       : nullptr;
  if(made && made->initial_scale_log2)
    {
      // The blocks of degree 0 have got their scale in the working basis
      std::vector<int64_t> local(pmp.num_matrices, 0);
      for(size_t i = 0; i < pmp.matrices.size(); ++i)
        {
          const size_t index = pmp.matrix_index_local_to_global.at(i);
          local.at(index) = pmp.matrices[i].sample_points.size() < 2
                              ? converted_scale_log2.at(index)
                              : made->initial_scale_log2->at(index);
        }
      result = gather_initial_scale_log2(std::move(local));
    }
  return result;
}

void print_initial_scale_log2(const std::vector<int64_t> &initial_scale_log2,
                              const Pmp2sdp_Parameters &parameters)
{
  if(!parameters.is_printing())
    return;
  const auto [min, max] = std::minmax_element(initial_scale_log2.begin(),
                                              initial_scale_log2.end());
  Output("Initial scales: if the objective b is not zero, SDPB starts block "
         "b at X = Omega_p 2^e_b, Y = Omega_d 2^-e_b, e_b from ",
         *min, " to ", *max, " (initial_scale_log2 in control.json)");
}
}
void set_initial_scale(Output_SDP &sdp,
                       const std::vector<int64_t> &converted_scale_log2,
                       const Polynomial_Matrix_Program &pmp,
                       const Reused_SDP *reuse, Basis_Change *basis_change,
                       const Pmp2sdp_Parameters &parameters)
{
  sdp.initial_scale_log2 = combine_initial_scale_log2(
    converted_scale_log2, pmp, reuse, basis_change);
  if(basis_change != nullptr)
    basis_change->converted_scale_log2
      = reuse != nullptr ? sdp.initial_scale_log2 : converted_scale_log2;
  print_initial_scale_log2(sdp.initial_scale_log2, parameters);
}
}
