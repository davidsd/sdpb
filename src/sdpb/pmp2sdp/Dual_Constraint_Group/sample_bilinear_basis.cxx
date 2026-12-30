// Given a vector of polynomials {q_0(x), q_1(x), ..., q_n(x)}
// of degree deg q_m(x) = m,
// a list of points {x_0 .. x_K}
// and scaling factors {s_0 .. s_K}, form the Matrix
//
//   {{ \sqrt(s_0) q_0(x_0), ..., \sqrt(s_K) q_0(x_K) },
//    { \sqrt(s_0) q_1(x_0), ..., \sqrt(s_K) q_1(x_K) },
//    ...
//    { \sqrt(s_0) q_n(x_0), ..., \sqrt(s_K) q_n(x_K) }}
//
// Input:
// - bilinearBasis: the vector {q_0(x), q_1(x), ..., q_n(x)}
// - samplePoints: the points {x_0, x_1, ... x_K}
// - sampleScalings: the scale factors {s_0, s_1, ... s_K}

#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "sample_bilinear_basis.hxx"

#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
Simple_Matrix<BigFloat>
sample_bilinear_basis(const Polynomial_Vector &bilinearBasis,
                      const std::vector<BigFloat> &samplePoints,
                      const std::vector<BigFloat> &sampleScalings)
{
  Simple_Matrix<BigFloat> b(bilinearBasis.size(), samplePoints.size());
  for(int k = 0; k < samplePoints.size(); k++)
    {
      const auto &x = samplePoints.at(k);
      const auto scale = Sqrt(sampleScalings.at(k));
      for(int i = 0; i < bilinearBasis.size(); i++)
        {
          b(i, k) = scale * bilinearBasis.at(i)(x);
        }
    }
  return b;
}

std::array<Simple_Matrix<BigFloat>, 2>
sample_bilinear_basis(const std::array<Polynomial_Vector, 2> &bilinear_basis,
                      const std::vector<BigFloat> &sample_points,
                      const std::vector<BigFloat> &sample_scalings)
{
  // The matrix Y has two blocks Y_1, Y_2.  The bilinear_bases for the
  // constraint matrices A_p are given by sampling the following
  // vectors for each block:
  //
  //   Y_1: {q_0(x), ..., q_delta1(x)}
  //   Y_2: {\sqrt(x) q_0(x), ..., \sqrt(x) q_delta2(x)

  std::array<Simple_Matrix<BigFloat>, 2> bilinear_bases;

  bilinear_bases[0]
    = sample_bilinear_basis(bilinear_basis[0], sample_points, sample_scalings);

  // The \sqrt(x) factors can be accounted for by replacing the
  // scale factors s_k with x_k s_k.
  std::vector<BigFloat> scaled_samples;
  for(size_t ii = 0; ii < sample_points.size(); ++ii)
    {
      scaled_samples.emplace_back(sample_points[ii] * sample_scalings[ii]);
    }
  bilinear_bases[1]
    = sample_bilinear_basis(bilinear_basis[1], sample_points, scaled_samples);
  return bilinear_bases;
}

namespace
{
// The n x K matrix with entries v_m(x_k) = sqrt(w_k) q_m(x_k), 0 <= m < n,
// where q_0, q_1, ... are orthonormal for sum_k w_k delta(x - x_k) and have
// positive leading coefficients, by the Stieltjes (Lanczos) recurrence
//
//   beta_{m+1} v_{m+1} = x v_m - alpha_m v_m - beta_m v_{m-1}
//
// applied to the vectors themselves. Each x v_m is made orthogonal to all
// the vectors before it, twice, not only to the two that the exact
// recurrence has: this keeps the rows orthonormal to the working precision.
Simple_Matrix<BigFloat>
sample_orthonormal_basis(const size_t n, const std::vector<BigFloat> &x,
                         const std::vector<BigFloat> &w)
{
  const size_t K = x.size();
  SDPB_ASSERT_EQUAL(w.size(), K);
  SDPB_ASSERT(n <= K, SDPB_DEBUG_STRING(n), SDPB_DEBUG_STRING(K));
  Simple_Matrix<BigFloat> v(n, K);
  if(n == 0)
    return v;

  // The vector that becomes the next row
  std::vector<BigFloat> next(K);
  const auto subtract_projection = [&](const size_t row) {
    BigFloat overlap = 0;
    for(size_t k = 0; k < K; ++k)
      overlap += v(row, k) * next[k];
    for(size_t k = 0; k < K; ++k)
      next[k] -= overlap * v(row, k);
  };
  const auto normalize_to = [&](const size_t row) {
    BigFloat norm2 = 0;
    for(size_t k = 0; k < K; ++k)
      norm2 += next[k] * next[k];
    SDPB_ASSERT(norm2 > 0, "Orthonormal basis: zero vector",
                SDPB_DEBUG_STRING(row), SDPB_DEBUG_STRING(n),
                SDPB_DEBUG_STRING(K));
    const BigFloat inverse_norm = 1 / Sqrt(norm2);
    for(size_t k = 0; k < K; ++k)
      v(row, k) = next[k] * inverse_norm;
  };

  for(size_t k = 0; k < K; ++k)
    {
      SDPB_ASSERT(w[k] >= 0, SDPB_DEBUG_STRING(k), SDPB_DEBUG_STRING(w[k]));
      next[k] = Sqrt(w[k]);
    }
  normalize_to(0);
  for(size_t m = 0; m + 1 < n; ++m)
    {
      for(size_t k = 0; k < K; ++k)
        next[k] = x[k] * v(m, k);
      for(int pass = 0; pass < 2; ++pass)
        for(size_t row = 0; row <= m; ++row)
          subtract_projection(row);
      normalize_to(m + 1);
    }
  return v;
}
}

std::array<Simple_Matrix<BigFloat>, 2>
sample_bilinear_basis(const Polynomial_Vector_Matrix &matrix)
{
  const auto &points = matrix.sample_points;
  const auto &scalings = matrix.reduced_sample_scalings;
  return sample_bilinear_basis(matrix.bilinear_basis, points, scalings);
}

std::array<Simple_Matrix<BigFloat>, 2>
sample_basis_at_encoding_points(const Polynomial_Vector_Matrix &matrix)
{
  return sample_orthonormal_basis(
    {matrix.bilinear_basis[0].size(), matrix.bilinear_basis[1].size()},
    matrix.encoding_points, matrix.encoding_scalings);
}

std::array<Simple_Matrix<BigFloat>, 2>
sample_orthonormal_basis(const std::array<size_t, 2> &basis_sizes,
                         const std::vector<BigFloat> &sample_points,
                         const std::vector<BigFloat> &sample_scalings)
{
  std::vector<BigFloat> odd_scalings;
  for(size_t k = 0; k < sample_points.size(); ++k)
    odd_scalings.push_back(sample_points[k] * sample_scalings.at(k));
  return {
    sample_orthonormal_basis(basis_sizes[0], sample_points, sample_scalings),
    sample_orthonormal_basis(basis_sizes[1], sample_points, odd_scalings)};
}
}
