// The second step of the two-set encoding (pmp2sdp --encodingPoints), as a
// function of its own: the SDP of one block, written at its approximation
// points, in; the same block written at given encoding points out.
//
// Input: a Dual_Constraint_Group whose rows are, for each matrix entry (r,s)
// and approximation point x_k (k = 0..K-1), sigma_k R^{rs}_n(x_k), with
// sigma_k the reduced sample scalings (what pmp2sdp's default encoding
// writes: B and c), and encoding points y_j with scalings w_j (j = 0..K-1).
// Output, for each entry (r,s):
//
//   row j = w_j sum_k l_k(y_j) row_k / sigma_k,
//
// l_k the Lagrange polynomials of the x_k: w_j times the degree-(K-1)
// interpolant of R at the approximation points, evaluated at y_j, computed
// from the values at the x_k (barycentric weights), not from polynomial
// coefficients.  The bilinear bases are the polynomials orthonormal for
// sum_j w_j delta(x - y_j) (even) and sum_j w_j y_j delta(x - y_j) (odd),
// times sqrt(w_j) and sqrt(w_j y_j), made by the three-term recurrence
// (sample_bilinear_basis_by_recurrence).  The objective and normalization
// do not change.  The same call re-encodes an SDP that is already written
// (a refresh of the points at an iterate, a neighbour's points) given its
// rows; no blocks or polynomial coefficients are needed.
//
// Precision: the Lagrange step cancels.  The returned estimate is
//
//   max_j log10( max_n sum_k |l_k(y_j) V_kn| / max_n |sum_k l_k(y_j) V_kn| ),
//
// V_kn = row_k / sigma_k, the number of decimal digits of the input rows
// that the output rows lose relative to their largest entry (given inputs
// accurate to the working precision).  pmp2sdp runs this step at
// --encodingExtraPrecision bits above --precision.

#include "../Dual_Constraint_Group.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/multimodular_blas.hxx"
#include "sdpb_util/Boost_Float.hxx"
#include "sdpb_util/assert.hxx"

#include <cmath>
#include <limits>
#include <optional>

std::array<El::Matrix<El::BigFloat>, 2> sample_bilinear_basis_by_recurrence(
  const std::array<size_t, 2> &basis_sizes,
  const std::vector<El::BigFloat> &sample_points,
  const std::vector<El::BigFloat> &sample_scalings);

// The K x K matrix L(j, k) = l_k(y_j) of the Lagrange polynomials of the
// points x at the points y (barycentric form; exact 0/1 where y_j = x_k).
El::Matrix<El::BigFloat>
lagrange_matrix(const std::vector<El::BigFloat> &x,
                const std::vector<El::BigFloat> &y)
{
  const size_t K = x.size();
  ASSERT(K > 0);
  std::vector<El::BigFloat> weights(K);
  for(size_t k = 0; k < K; ++k)
    {
      El::BigFloat p = 1;
      for(size_t l = 0; l < K; ++l)
        if(l != k)
          {
            ASSERT(x[k] != x[l], "approximation points must be distinct",
                   DEBUG_STRING(k), DEBUG_STRING(l));
            p *= x[k] - x[l];
          }
      weights[k] = 1 / p;
    }
  El::Matrix<El::BigFloat> L(y.size(), K);
  for(size_t j = 0; j < y.size(); ++j)
    {
      std::optional<size_t> equal;
      El::BigFloat ell = 1;
      for(size_t k = 0; k < K; ++k)
        {
          if(y[j] == x[k])
            equal = k;
          ell *= y[j] - x[k];
        }
      for(size_t k = 0; k < K; ++k)
        {
          if(equal.has_value())
            L.Set(j, k, k == equal.value() ? 1 : 0);
          else
            L.Set(j, k, ell * weights[k] / (y[j] - x[k]));
        }
    }
  return L;
}

namespace
{
  // W := A B (A K x K, B K x n, local) by multimodular BLAS
  // (sdpb_util/multimodular_gemm.cxx, the product of sdpb's kernels): row i
  // of A and column j of B in fixed point with their own scales 2^e_i,
  // 2^e_j and guard_bits extra bits, so the error of W_ij is about
  // K 2^(e_i + e_j - precision - guard_bits): a normwise bound, where
  // El::Gemm's is componentwise, ~K 2^-precision (|A| |B|)_ij. ~7x El::Gemm's
  // GMP loops at the conversion's 896 bits (K 63, n 3407).
  // Returns false (W untouched) when the kernels don't reach that precision.
  bool multimodular_product(const El::Matrix<El::BigFloat> &A,
                            const El::Matrix<El::BigFloat> &B,
                            El::Matrix<El::BigFloat> &W, const long guard_bits)
  {
    Multimodular_Blas_Config config;
    config.guard_bits = int(guard_bits);
    if(!multimodular_precision_supported(config, El::gmp::Precision()))
      return false;
    Multimodular_Blas_Timings timings;
    El::Zeros(W, A.Height(), B.Width());
    // W -= A B, then W := -W (exact)
    multimodular_gemm_sub(W, A, El::NORMAL, B, false, config, timings);
    for(El::Int j = 0; j < W.Width(); ++j)
      for(El::Int i = 0; i < W.Height(); ++i)
        {
          mpf_ptr w = W(i, j).gmp_float.get_mpf_t();
          mpf_neg(w, w);
        }
    return true;
  }

  // binary exponent e of x, 2^(e-1) <= |x| < 2^e; false for 0
  bool binary_exponent(const El::BigFloat &x, long &e)
  {
    if(x.Sign() == 0)
      return false;
    mpf_get_d_2exp(&e, x.gmp_float.get_mpf_t());
    return true;
  }

  // W = L V and W_abs = |L| |V| for the two-set encoding. W_abs has no
  // cancellation, so the normwise bound of 64 guard bits is componentwise
  // for it (to 2^-(precision + 64 - log2 K - extra) of an entry, below).
  // Then W = L V with the guard bits that make its normwise error bound
  // componentwise, as El::Gemm's: 64 plus the largest gap
  // extra = max_ij (e_i + e_j - e(W_abs_ij)) between an entry's normwise
  // scale and its |L| |V| (the gap is large where a column of V spans many
  // orders over the points: the walk's points.json, not the default points,
  // whose L is the identity). El::Gemm when the kernels don't reach it.
  //
  // over runs of at most chunk_columns columns of V, in two passes
  // (|V| and W_abs, then V and W in the same two matrices), so that a
  // block's products need two K x chunk_columns matrices, not four
  // K x (N + 1) (each the size of an entry's rows of B). Each run's product
  // makes the residues of L (K x K) again, so a run is many times K wide:
  // 256 columns made the conversion 5% slower than whole rows (t03-sub24,
  // K ~ 50), 1024 as fast. Both products
  // give each column of W from its own column of V alone (multimodular:
  // the primes depend on the bits and K, each column has its own scale and
  // the CRT is per entry; El::Gemm: a loop per entry), and extra is the
  // maximum over all columns, taken in the first pass: W and W_abs are the
  // same bits as products over all columns at once.
  constexpr El::Int chunk_columns = 1024;

  void el_gemm(const El::Matrix<El::BigFloat> &A,
               const El::Matrix<El::BigFloat> &B, El::Matrix<El::BigFloat> &C)
  {
    El::Zeros(C, A.Height(), B.Width());
    El::Gemm(El::NORMAL, El::NORMAL, El::BigFloat(1), A, B, El::BigFloat(0),
             C);
  }
}

double reencode_dual_constraint_group(
  Dual_Constraint_Group &group,
  const std::vector<El::BigFloat> &approximation_points,
  const std::vector<El::BigFloat> &approximation_scalings,
  const std::vector<El::BigFloat> &encoding_points,
  const std::vector<El::BigFloat> &encoding_scalings,
  const std::array<size_t, 2> &basis_sizes)
{
  const size_t K = approximation_points.size();
  ASSERT_EQUAL(group.num_points, K);
  ASSERT_EQUAL(approximation_scalings.size(), K);
  ASSERT_EQUAL(encoding_points.size(), K,
               "the number of encoding points must be the number of "
               "approximation points");
  ASSERT_EQUAL(encoding_scalings.size(), K);
  const size_t num_entries = group.dim * (group.dim + 1) / 2;
  ASSERT_EQUAL(group.constraint_constants.size(), K * num_entries);
  if(!group.segments)
    ASSERT_EQUAL(group.constraint_matrix.Height(), K * num_entries);

  const auto L = lagrange_matrix(approximation_points, encoding_points);
  El::Matrix<El::BigFloat> L_abs(K, K);
  for(size_t j = 0; j < K; ++j)
    for(size_t k = 0; k < K; ++k)
      L_abs.Set(j, k, El::Abs(L.CRef(j, k)));
  // exponents of L's rows (the products' row scales)
  const long none = std::numeric_limits<long>::min();
  std::vector<long> eL(K, none);
  {
    long e;
    for(size_t k = 0; k < K; ++k)
      for(size_t i = 0; i < K; ++i)
        if(binary_exponent(L.CRef(i, k), e))
          eL[i] = std::max(eL[i], e);
  }
  std::vector<El::BigFloat> inv(K);
  for(size_t k = 0; k < K; ++k)
    inv[k] = 1 / approximation_scalings[k];

  double digits_lost = 0;
  // pass 1: |V| and W_abs = |L| |V|; pass 2: V and W = L V, in the same two
  El::Matrix<El::BigFloat> V, W;
  const El::BigFloat zero(0);
  // the columns of [c | B]: n = 0 is c
  for(size_t e = 0; e < num_entries; ++e)
    {
      // L acts separately on each polynomial. Omitting an identically
      // zero column cannot change the guard-bit maximum or either product.
      std::vector<El::BigFloat *> columns{group.constraint_constants.data() + e * K};
      for(size_t n = 0; n < group.matrix_width(); ++n)
        if(auto *segment = group.sample_segment(e, n))
          columns.push_back(segment);
      const El::Int num_columns = columns.size();
      // V(k, n) = row k of [c | B] over sigma_k, for the columns from n0
      auto fill = [&](El::Matrix<El::BigFloat> &M, const El::Int n0,
                      const El::Int width, const bool absolute) {
        M.Resize(K, width);
        for(El::Int c = 0; c < width; ++c)
          for(size_t k = 0; k < K; ++k)
            {
              const El::Int n = n0 + c;
              const El::BigFloat v
                = columns[n][k] * inv[k];
              M.Set(k, c, absolute ? El::Abs(v) : v);
            }
      };
      // pass 1: W_abs = |L| |V|, the rows' largest |L| |V|, and extra
      bool multimodular = true;
      long extra = 0;
      std::vector<El::BigFloat> row_abs_max(K, zero), row_max(K, zero);
      for(El::Int n0 = 0; n0 < num_columns; n0 += chunk_columns)
        {
          const El::Int width = std::min(chunk_columns, num_columns - n0);
          fill(V, n0, width, true);
          if(multimodular)
            multimodular = multimodular_product(L_abs, V, W, 64);
          if(!multimodular)
            el_gemm(L_abs, V, W);
          long e;
          for(El::Int c = 0; c < width; ++c)
            {
              long eV = none;
              for(size_t k = 0; k < K; ++k)
                if(binary_exponent(V.CRef(k, c), e))
                  eV = std::max(eV, e);
              for(size_t i = 0; i < K; ++i)
                {
                  if(multimodular && eL[i] != none && eV != none
                     && binary_exponent(W.CRef(i, c), e))
                    extra = std::max(extra, eL[i] + eV - e);
                  row_abs_max[i] = std::max(row_abs_max[i], W.CRef(i, c));
                }
            }
        }
      // multimodular_product's support depends only on the guard bits and
      // the precision: the first chunk decides for all
      // pass 2: W = L V (+ 2: W_abs's own rounding and the exponents' 1-bit
      // slack), the rows' largest |W|, and the rows written at the encoding
      // points; a column of [c | B] is read (fill) before it is written
      for(El::Int n0 = 0; n0 < num_columns; n0 += chunk_columns)
        {
          const El::Int width = std::min(chunk_columns, num_columns - n0);
          fill(V, n0, width, false);
          if(!multimodular || !multimodular_product(L, V, W, 64 + extra + 2))
            el_gemm(L, V, W);
          for(size_t j = 0; j < K; ++j)
            {
              const El::BigFloat &w = encoding_scalings[j];
              for(El::Int c = 0; c < width; ++c)
                {
                  row_max[j] = std::max(row_max[j], El::Abs(W.CRef(j, c)));
                  const El::Int n = n0 + c;
                  if(n == 0)
                    columns[n][j] = w * W.CRef(j, c);
                  else
                    {
                      const El::BigFloat value = w * W.CRef(j, c);
                      columns[n][j] = value;
                    }
                }
            }
        }
      for(size_t j = 0; j < K; ++j)
        if(row_max[j] > zero)
          digits_lost = std::max(
            digits_lost, static_cast<double>(log10(
                           to_Boost_Float(row_abs_max[j] / row_max[j]))));
    }

  group.bilinear_bases = sample_bilinear_basis_by_recurrence(
    basis_sizes, encoding_points, encoding_scalings);
  return digits_lost;
}
