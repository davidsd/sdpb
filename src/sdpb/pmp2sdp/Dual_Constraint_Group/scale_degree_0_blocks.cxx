#include "sdpb/matrix/kernels/smallest_eigenvalue.hxx"
#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "scale_degree_0_blocks.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "compute_initial_scale_log2.hxx"
#include "sdpb/sdpb_util/Byte_Buffer.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/gather_bytes.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <algorithm>
#include <cmath>
#include <limits>

namespace Sdpb
{
namespace
{
constexpr double minus_infinity = -std::numeric_limits<double>::infinity();

double largest_log2(const Dual_Constraint_Group &group)
{
  double result = minus_infinity;
  for(const auto &x : group.constraint_constants)
    result = std::max(result, log2_abs(x));
  for(const auto &x : group.constraint_matrix.values())
    result = std::max(result, log2_abs(x));
  return result;
}

// log2 of b, the bilinear basis of a block of degree 0
double degree_0_basis_log2(const Dual_Constraint_Group &group)
{
  const auto &basis = group.bilinear_bases[0];
  SDPB_ASSERT(
    basis.Height() == 1 && basis.Width() == 1 && basis(0, 0).Sign() != 0,
    "A block of degree 0 has a nonzero 1x1 even bilinear basis",
    SDPB_DEBUG_STRING(group.block_index), SDPB_DEBUG_STRING(basis.Height()),
    SDPB_DEBUG_STRING(basis.Width()));
  return log2_abs(basis(0, 0));
}

// Scale a nonzero positive semidefinite matrix into the range of double.
// Its largest eigenvalue is minus the smallest eigenvalue of its negative.
double largest_eigenvalue_log2(const Simple_Matrix<BigFloat> &M)
{
  const size_t size = M.Height();
  double largest_diagonal = minus_infinity;
  for(size_t i = 0; i < size; ++i)
    largest_diagonal = std::max(largest_diagonal, log2_abs(M(i, i)));
  if(largest_diagonal == minus_infinity)
    return minus_infinity;
  const long shift = std::lround(largest_diagonal);

  Simple_Matrix<double> A(size, size);
  for(size_t j = 0; j < size; ++j)
    for(size_t i = 0; i < size; ++i)
      {
        BigFloat x(M(i, j));
        multiply_by_power_of_2(x.gmp_float, -shift);
        A(i, j) = -x.gmp_float.get_d();
      }
  const double eigenvalue = -kernels::smallest_eigenvalue(size, A.Buffer());
  return std::log2(eigenvalue) + static_cast<double>(shift);
}

// Every rank's elements, ordered by block index
Block_Log2 all_gather(const Block_Log2 &local, const mpi::Comm &comm)
{
  Byte_Writer writer;
  for(const auto &[index, value] : local)
    {
      writer.put(index);
      writer.put(value);
    }
  const auto bytes = all_gather_bytes(writer.bytes(), comm.comm);

  Block_Log2 result;
  for(Byte_Reader reader(bytes); !reader.at_end();)
    {
      const auto index = reader.get<size_t>();
      result.emplace_back(index, reader.get<double>());
    }
  std::sort(result.begin(), result.end());
  for(size_t i = 1; i < result.size(); ++i)
    SDPB_ASSERT(result[i - 1].first != result[i].first, "Block ",
                result[i].first, " is on more than one rank");
  return result;
}
}

double Encoding_Scale::median_log2() const
{
  std::vector<double> values;
  for(const auto &[index, value] : encoded)
    values.push_back(value);
  return values.empty() ? 0 : median(values);
}

int64_t Encoding_Scale::degree_0_exponent(const double block_log2) const
{
  return encoded.empty() ? 0 : std::llround(median_log2() - block_log2);
}

Encoding_Scale
gather_encoding_scale(const Block_Log2 &encoded, const Block_Log2 &degree_0,
                      const mpi::Comm &comm)
{
  return {all_gather(encoded, comm), all_gather(degree_0, comm)};
}

void add_block_log2(const Dual_Constraint_Group &group, Block_Log2 &encoded,
                    Block_Log2 &degree_0)
{
  const double largest = largest_log2(group);
  if(largest == minus_infinity)
    return;
  if(group.num_points > 1)
    encoded.emplace_back(group.block_index, largest);
  else
    degree_0.emplace_back(group.block_index,
                          largest - 2 * degree_0_basis_log2(group));
}

double degree_0_term_log2(const Dual_Constraint_Group &group)
{
  // The largest eigenvalue of B^T B / b^4 is that of B B^T / b^4, which has
  // one row for each pair (r,s)
  const auto &stored = group.constraint_matrix;
  Simple_Matrix<BigFloat> BBt(stored.Height(), stored.Height());
  for(size_t j = 0; j < stored.Height(); ++j)
    for(size_t i = 0; i <= j; ++i)
      {
        for(size_t k = 0; k < stored.Width(); ++k)
          BBt(i, j) += stored(i, k) * stored(j, k);
        if(i != j)
          BBt(j, i) = BBt(i, j);
      }
  return largest_eigenvalue_log2(BBt) - 4 * degree_0_basis_log2(group);
}

void scale_rows(Dual_Constraint_Group &group, const int64_t exponent)
{
  for(auto *numbers :
      {&group.constraint_constants, &group.constraint_matrix.values()})
    for(auto &x : *numbers)
      multiply_by_power_of_2(x.gmp_float, exponent);
}

void scale_degree_0_block(Dual_Constraint_Group &group,
                          Polynomial_Vector_Matrix &m, const int64_t exponent)
{
  scale_rows(group, exponent);
  for(auto *numbers : {&m.sample_scalings, &m.reduced_sample_scalings})
    for(auto &x : *numbers)
      multiply_by_power_of_2(x.gmp_float, exponent);
}
}
