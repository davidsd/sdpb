#include "interpolate_to_encoding_points.hxx"

#include "balance_encoding_scalings.hxx"
#include "sample_bilinear_basis.hxx"
#include "sdpb/pmp2sdp/multimodular/multimodular_product.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"
#include "sdpb/sdpb_util/parallel_for_ranges.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"

#include <algorithm>
#include <cmath>
#include <optional>

namespace Sdpb
{
// By the barycentric formula, l_k(y) = l(y) b_k / (y - x_k) with
// l(y) = prod_k (y - x_k), b_k = 1 / prod_(i != k) (x_k - x_i)
Simple_Matrix<BigFloat>
lagrange_matrix(const std::vector<BigFloat> &x, const std::vector<BigFloat> &y)
{
  const size_t K = x.size();
  SDPB_ASSERT(K > 0);
  std::vector<BigFloat> weights(K);
  for(size_t k = 0; k < K; ++k)
    {
      BigFloat product = 1;
      for(size_t i = 0; i < K; ++i)
        if(i != k)
          {
            SDPB_ASSERT(x[k] != x[i], "The points must be distinct",
                        SDPB_DEBUG_STRING(k), SDPB_DEBUG_STRING(i));
            product *= x[k] - x[i];
          }
      weights[k] = 1 / product;
    }
  Simple_Matrix<BigFloat> L(y.size(), K);
  for(size_t j = 0; j < y.size(); ++j)
    {
      const auto equal = std::find(x.begin(), x.end(), y[j]);
      if(equal != x.end())
        {
          for(size_t k = 0; k < K; ++k)
            L(j, k) = x.begin() + k == equal ? 1 : 0;
          continue;
        }
      BigFloat node_polynomial = 1;
      for(size_t k = 0; k < K; ++k)
        node_polynomial *= y[j] - x[k];
      for(size_t k = 0; k < K; ++k)
        L(j, k) = node_polynomial * weights[k] / (y[j] - x[k]);
    }
  return L;
}

namespace
{
using Matrix = Simple_Matrix<BigFloat>;

// W = A B by multimodular_product(), whose error for W_ij is relative to the
// largest entries of A's row i and B's column j. Direct sums above the precision
// that supports.
void multiply(const Matrix &A, const Matrix &B, const long guard_bits,
              Matrix &W)
{
  W.Resize(A.Height(), B.Width(), A.Height());
  if(multimodular_product_is_supported(guard_bits))
    {
      multimodular_product(W, A, B, guard_bits);
      return;
    }
  for(size_t j = 0; j < B.Width(); ++j)
    {
      for(size_t i = 0; i < A.Height(); ++i)
        W(i, j).Zero();
      for(size_t k = 0; k < A.Width(); ++k)
        for(size_t i = 0; i < A.Height(); ++i)
          W(i, j) += A(i, k) * B(k, j);
    }
}

// Some of the columns of [c | B] for one pair (r,s), num_points rows each
struct Column_Run
{
  size_t pair;
  std::vector<BigFloat *> columns;
};

// All columns that are not identically zero: the step to other points acts on
// each column of each pair by itself. Runs of up to max_columns.
std::vector<Column_Run>
column_runs(Dual_Constraint_Group &group, const size_t max_columns)
{
  const size_t num_pairs = group.dim * (group.dim + 1) / 2;
  std::vector<Column_Run> runs;
  for(size_t pair = 0; pair < num_pairs; ++pair)
    {
      runs.push_back(
        {pair, {group.constraint_constants.data() + pair * group.num_points}});
      for(size_t n = 0; n < group.constraint_matrix.Width(); ++n)
        if(auto *column = group.constraint_matrix.segment(pair, n))
          {
            if(runs.back().columns.size() == max_columns)
              runs.push_back({pair, {}});
            runs.back().columns.push_back(column);
          }
    }
  return runs;
}

// The products W = L V, V the values R(x_k) of some columns.
//
// A sum over k in W_ij cancels, and multimodular_product()'s error is relative to
// the largest entries of L's row i and V's column j, whose product can be much
// larger than any term of the sum: a column of V may span many orders of
// magnitude over the points. An error relative to the terms, as a direct sum's,
// takes as many more guard bits as the largest ratio between the two:
//
//   max_ij  max_k |L_ik| max_k |V_kj| / (|L| |V|)_ij.
//
// |L| |V| has no cancellation, so the usual guard bits give it well, unless it
// is below that error itself: then its terms are added one by one.
class Lagrange_Step
{
public:
  Lagrange_Step(const std::vector<BigFloat> &sample_points,
                const std::vector<BigFloat> &sample_scalings,
                const std::vector<BigFloat> &encoding_points)
      : K(sample_points.size()),
        L(lagrange_matrix(sample_points, encoding_points)),
        L_abs(L),
        L_exponents(K)
  {
    for(size_t k = 0; k < K; ++k)
      for(size_t j = 0; j < K; ++j)
        {
          L_abs(j, k) = Abs(L(j, k));
          L_exponents[j]
            = std::max(L_exponents[j], binary_exponent(L(j, k).gmp_float));
        }
    for(const auto &scaling : sample_scalings)
      inverse_scalings.push_back(1 / scaling);
  }

  // For the rows of some columns: the largest |L| |V| in each row, and the
  // guard bits that these columns need beyond the usual ones
  struct Sizes
  {
    std::vector<BigFloat> row_max;
    long extra_guard_bits = 0;
  };
  Sizes sizes(const Column_Run &run, Matrix &V, Matrix &W) const
  {
    set_values(run, V);
    for(size_t c = 0; c < V.Width(); ++c)
      for(size_t k = 0; k < K; ++k)
        V(k, c) = Abs(V(k, c));
    multiply(L_abs, V, guard_bits, W);
    Sizes result{std::vector<BigFloat>(K, BigFloat(0))};
    for(size_t c = 0; c < W.Width(); ++c)
      {
        std::optional<long> V_exponent;
        for(size_t k = 0; k < K; ++k)
          V_exponent
            = std::max(V_exponent, binary_exponent(V(k, c).gmp_float));
        // The constants c are a column also if they are zero
        if(!V_exponent.has_value())
          continue;
        for(size_t j = 0; j < K; ++j)
          {
            const long largest = L_exponents[j].value() + V_exponent.value();
            BigFloat size = W(j, c);
            auto exponent = binary_exponent(size.gmp_float);
            if(!exponent.has_value()
               || largest - exponent.value()
                    > static_cast<long>(gmp::Precision()))
              {
                size = 0;
                for(size_t k = 0; k < K; ++k)
                  size += L_abs(j, k) * V(k, c);
                exponent = binary_exponent(size.gmp_float);
              }
            result.row_max[j] = std::max(result.row_max[j], size);
            if(exponent.has_value())
              result.extra_guard_bits = std::max(result.extra_guard_bits,
                                                 largest - exponent.value());
          }
      }
    return result;
  }

  // W = L V
  void apply(const Column_Run &run, const long extra_guard_bits, Matrix &V,
             Matrix &W) const
  {
    set_values(run, V);
    // 2 more for the rounding of |L| |V| and of the exponents
    multiply(L, V, guard_bits + extra_guard_bits + 2, W);
  }

private:
  static constexpr long guard_bits = 64;
  const size_t K;
  Matrix L, L_abs;
  // Of the largest entry in each row of L
  std::vector<std::optional<long>> L_exponents;
  std::vector<BigFloat> inverse_scalings;

  // V(k, c) = R(x_k) of the run's column c
  void set_values(const Column_Run &run, Matrix &V) const
  {
    V.Resize(K, run.columns.size(), K);
    for(size_t c = 0; c < V.Width(); ++c)
      for(size_t k = 0; k < K; ++k)
        V(k, c) = run.columns[c][k] * inverse_scalings[k];
  }
};

// Columns multiplied at once. A product makes the residues of the K x K
// matrix L again, so a run is many times K wide; several threads need several
// runs from a block.
size_t columns_at_once(const size_t num_threads)
{
  return num_threads > 1 ? 256 : 1024;
}

// Call f(run index, V, W) for each run, V and W work space of the thread
template <class F>
void for_each_run(const size_t num_runs, const size_t num_threads, const F &f)
{
  parallel_for_ranges(num_runs, num_threads,
                      [&](const size_t begin, const size_t end) {
                        Matrix V, W;
                        for(size_t run = begin; run < end; ++run)
                          f(run, V, W);
                      });
}

void set_max(std::vector<BigFloat> &a, const std::vector<BigFloat> &b)
{
  for(size_t j = 0; j < a.size(); ++j)
    a[j] = std::max(a[j], b.at(j));
}
}

double interpolate_to_encoding_points(Dual_Constraint_Group &group,
                                      const Polynomial_Vector_Matrix &m,
                                      const size_t num_threads)
{
  const size_t K = group.num_points;
  const auto &encoding_scalings = m.encoding_scalings;
  SDPB_ASSERT_EQUAL(m.sample_points.size(), K);
  SDPB_ASSERT_EQUAL(m.encoding_points.size(), K);
  SDPB_ASSERT_EQUAL(encoding_scalings.size(), K);

  const Lagrange_Step step(m.sample_points, m.reduced_sample_scalings,
                           m.encoding_points);
  const auto runs = column_runs(group, columns_at_once(num_threads));

  // For each pair (r,s) of the matrix, over its columns
  const size_t num_pairs = group.dim * (group.dim + 1) / 2;
  const std::vector<BigFloat> zeros(K, BigFloat(0));
  std::vector<Lagrange_Step::Sizes> pair_sizes(num_pairs, {zeros});
  std::vector<std::vector<BigFloat>> pair_row_max(num_pairs, zeros);

  std::vector<Lagrange_Step::Sizes> run_sizes(runs.size());
  for_each_run(runs.size(), num_threads,
               [&](const size_t r, Matrix &V, Matrix &W) {
                 run_sizes[r] = step.sizes(runs[r], V, W);
               });
  for(size_t r = 0; r < runs.size(); ++r)
    {
      auto &sizes = pair_sizes.at(runs[r].pair);
      set_max(sizes.row_max, run_sizes[r].row_max);
      sizes.extra_guard_bits
        = std::max(sizes.extra_guard_bits, run_sizes[r].extra_guard_bits);
    }

  std::vector<std::vector<BigFloat>> run_row_max(runs.size(), zeros);
  for_each_run(
    runs.size(), num_threads, [&](const size_t r, Matrix &V, Matrix &W) {
      const auto &run = runs[r];
      step.apply(run, pair_sizes[run.pair].extra_guard_bits, V, W);
      for(size_t c = 0; c < W.Width(); ++c)
        for(size_t j = 0; j < K; ++j)
          {
            run_row_max[r][j] = std::max(run_row_max[r][j], Abs(W(j, c)));
            run.columns[c][j] = encoding_scalings[j] * W(j, c);
          }
    });
  for(size_t r = 0; r < runs.size(); ++r)
    set_max(pair_row_max.at(runs[r].pair), run_row_max[r]);

  double bits_lost = 0;
  for(size_t pair = 0; pair < num_pairs; ++pair)
    for(size_t j = 0; j < K; ++j)
      if(pair_row_max[pair][j].Sign() != 0)
        bits_lost = std::max(bits_lost, log2_abs(pair_sizes[pair].row_max[j])
                                          - log2_abs(pair_row_max[pair][j]));

  group.bilinear_bases = sample_basis_at_encoding_points(m);
  return bits_lost * std::log10(2.0);
}
}
