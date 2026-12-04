// Two-set encoding (pmp2sdp --encodingPoints): the start scale of
// SDPB on the re-encoded SDP.
//
// SDPB starts at X = Omega_p 1, Y = Omega_d 1, x = 0, y = 0, and users tune
// Omega for the default encoding.  The two-set encoding writes each block at
// other points with other scalings: its rows of B and c come out many orders
// of magnitude below the default's (3d Ising with the stress tensor at
// N = 253: ~50 orders, block-dependent), while its bilinear bases stay
// orthonormal, so A_p keeps its size.  As scale_degree_0_blocks.cxx explains,
// multiplying a block's rows of B and c by s with A_p fixed is the same
// constraint with that block's x and X divided by s and its Y multiplied by
// s.  So the solution of the two-set SDP has X ~ 10^50 larger than the
// default's, and from X = Omega_p 1 with the default's Omega_p the first
// step is ~1e-189 and SDPB never moves (maxComplementarity at every
// precision from 384 to 960 bits; Omega_primal 1e60-1e70 by hand passes).
//
// Here pmp2sdp measures, for every block b, how far the two-set encoding
// moved it from the default encoding, and writes the start that corresponds
// to the default's: X_b = Omega_p 2^e_b, Y_b = Omega_d 2^-e_b (mu = Tr(XY)/
// dim is unchanged), with
//
//   e_b = round( median_n [ log2 C_def,n - log2 C_ts,n ]
//                + log2 S_ts - log2 S_def ),
//
// C_n the largest |entry| of column n of [c | B] in the block (columns that
// are zero in either encoding are left out), and S the median over the
// sample points of the even bilinear basis' squared norm (the size of A_p).
// The first term is the block's row scale (the median over columns, so that
// one column that cancels to almost zero cannot move it); the second is the
// change in the size of A_p (zero to a fraction of a bit for orthonormal
// bases).  A block of degree 0 is not re-encoded, only multiplied by 2^e
// (scale_degree_0_blocks): its e_b is -e exactly.  The exponents are
// written to control.json ("initial_scale_log2") by every two-set pmp2sdp;
// SDPB applies them on a cold start when the objective b has a nonzero
// entry (SDP_Solver.cxx, apply_encoding_start_scale; not an option):
// a feasibility problem, b = 0, sets no scale for x, and on allowed
// gaps and sigma-epsilon points the derived start made Cholesky(Q) fail at
// a low working precision while the start as given passed.

#include "../Dual_Constraint_Group.hxx"
#include "sdpb_util/assert.hxx"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace
{
  // log2 |x| (x != 0)
  double log2_abs(const El::BigFloat &x)
  {
    long exponent;
    const double mantissa = mpf_get_d_2exp(&exponent, x.gmp_float.get_mpf_t());
    return static_cast<double>(exponent) + std::log2(std::abs(mantissa));
  }

  double median(std::vector<double> values)
  {
    ASSERT(!values.empty());
    std::sort(values.begin(), values.end());
    const size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : (values[n / 2 - 1] + values[n / 2]) / 2;
  }
}

std::vector<double> column_log2_max_abs(const Dual_Constraint_Group &group)
{
  const auto &B = group.constraint_matrix;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> result(group.matrix_width() + 1, nan);
  auto update = [](double &r, const El::BigFloat &x) {
    if(mpf_sgn(x.gmp_float.get_mpf_t()) == 0)
      return;
    const double value = log2_abs(x);
    if(std::isnan(r) || value > r)
      r = value;
  };
  for(const auto &c : group.constraint_constants)
    update(result[0], c);
  if(group.segments)
    {
      const auto &segments = *group.segments;
      for(size_t j = 0; j < segments.width; ++j)
        for(size_t pair = 0; pair < segments.pairs; ++pair)
          {
            const size_t at = segments.offset(pair, j);
            if(at != Sampled_Segments::absent)
              for(size_t k = 0; k < segments.length; ++k)
                update(result[j + 1], segments.values[at + k]);
          }
      return result;
    }
  for(El::Int j = 0; j < B.Width(); ++j)
    for(El::Int i = 0; i < B.Height(); ++i)
      update(result[j + 1], B.CRef(i, j));
  return result;
}

double basis_log2_scale(const El::Matrix<El::BigFloat> &even_basis)
{
  std::vector<double> norms;
  for(El::Int k = 0; k < even_basis.Width(); ++k)
    {
      El::BigFloat sum = 0;
      for(El::Int i = 0; i < even_basis.Height(); ++i)
        sum += even_basis.CRef(i, k) * even_basis.CRef(i, k);
      if(mpf_sgn(sum.gmp_float.get_mpf_t()) != 0)
        norms.push_back(log2_abs(sum));
    }
  return norms.empty() ? 0 : median(norms);
}

std::optional<int64_t> block_start_scale(const Dual_Constraint_Group &group)
{
  if(group.default_column_log2.empty())
    return std::nullopt;
  const auto after = column_log2_max_abs(group);
  ASSERT_EQUAL(after.size(), group.default_column_log2.size());
  std::vector<double> differences;
  for(size_t n = 0; n < after.size(); ++n)
    {
      const double before = group.default_column_log2[n];
      if(!std::isnan(before) && !std::isnan(after[n]))
        differences.push_back(before - after[n]);
    }
  if(differences.empty())
    return std::nullopt;
  const double row = median(differences);
  const double basis
    = basis_log2_scale(group.bilinear_bases[0]) - group.default_basis_log2;
  const double e = std::round(row + basis);
  ASSERT(std::abs(e) < 1e6, "encoding start scale out of range",
         DEBUG_STRING(group.block_index), DEBUG_STRING(row),
         DEBUG_STRING(basis));
  return static_cast<int64_t>(e);
}

Encoding_Start_Scale
encoding_start_scale(const std::vector<Dual_Constraint_Group> &groups,
                     const size_t num_blocks, const El::mpi::Comm &comm)
{
  std::vector<int64_t> local(num_blocks, 0);
  for(const auto &group : groups)
    {
      ASSERT(group.block_index < num_blocks);
      if(const auto e = block_start_scale(group); e.has_value())
        local.at(group.block_index) = e.value();
    }
  return reduce_start_scale(local, comm);
}

Encoding_Start_Scale reduce_start_scale(const std::vector<int64_t> &local,
                                        const El::mpi::Comm &comm)
{
  const size_t num_blocks = local.size();
  Encoding_Start_Scale result;
  result.log2_factor.resize(num_blocks);
  MPI_Allreduce(local.data(), result.log2_factor.data(),
                static_cast<int>(num_blocks), MPI_INT64_T, MPI_SUM, comm.comm);
  if(num_blocks > 0)
    {
      std::vector<double> e(result.log2_factor.begin(),
                            result.log2_factor.end());
      const double l = std::log10(2.0);
      result.min_log10 = *std::min_element(e.begin(), e.end()) * l;
      result.max_log10 = *std::max_element(e.begin(), e.end()) * l;
      result.median_log10 = median(e) * l;
    }
  return result;
}
