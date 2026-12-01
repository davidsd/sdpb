#include "interpolate.hxx"
#include "zero_depth.hxx"
#include "spectrum/Zero_Test.hxx"

#include <algorithm>
#include "pmp/PMP_Info.hxx"
#include "sdpb_util/Boost_Float.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/Timers/Timers.hxx"

#include <El.hpp>

#include <optional>


std::pair<std::vector<El::BigFloat>, std::vector<El::BigFloat>>
find_real_positive_critical_points_and_minima_sorted(
  const Boost_Polynomial &polynomial, const El::BigFloat &min_zero_distance,
  Timers &timers);

namespace
{
  // For each block j, we want to build a matrix function that is equal to (c-B.y) at the sample points x_k
  // m_j_{r, s}(x_k) = (c - B.y) _{j, r, s, k}
  //
  // m_j_{r, s}(x)
  //   = p_{j, r, s}(x)*reduced_prefactor_j(x)
  //   p is polynomial
  // How to build it:
  // - divide (c-B.y)_{j,r,s,k} by reduced_prefactor_j(x_k)
  // - for each {j,r,s}, build interpolating polynomial p_{j,r,s}(x), degree = (num_points - 1)
  Simple_Matrix<Boost_Polynomial> get_interpolated_polynomial_matrix(
    const El::Matrix<El::BigFloat> &c_minus_By_block, const PVM_Info &pvm,
    Timers &timers)
  {
    Scoped_Timer timer(timers, "interpolate");
    const auto height = pvm.dim;
    const auto width = height;
    const size_t num_points = pvm.sample_points.size();

    Simple_Matrix<Boost_Polynomial> interpolation_matrix(height, width);

    const auto lagrange_basis = get_lagrange_basis(pvm.sample_points);

    ASSERT_EQUAL(c_minus_By_block.Height(),
                 height * (height + 1) / 2 * num_points);
    ASSERT_EQUAL(c_minus_By_block.Width(), 1);
    {
      int rsk_index = 0;
      for(int i = 0; i < height; ++i)
        {
          for(int j = 0; j <= i; ++j)
            {
              std::vector<El::BigFloat> ys;
              for(size_t k = 0; k < num_points; ++k)
                {
                  const auto &scale = pvm.reduced_sample_scalings.at(k);
                  ys.push_back(c_minus_By_block.CRef(rsk_index) / scale);

                  ++rsk_index;
                }

              interpolation_matrix(i, j) = interpolate(lagrange_basis, ys);
              // Symmetrize
              if(i != j)
                interpolation_matrix(j, i) = interpolation_matrix(i, j);
            }
        }
    }
    return interpolation_matrix;
  }

  Boost_Float eval_determinant(
    const Simple_Matrix<Boost_Polynomial> &interpolated_poly_matrix,
    const Damped_Rational &reduced_prefactor, const Boost_Float &x)
  {
    const auto height = interpolated_poly_matrix.Height();
    const auto width = interpolated_poly_matrix.Width();
    ASSERT_EQUAL(height, width);

    El::Matrix<El::BigFloat> poly_values(height, width);
    for(int i = 0; i < height; ++i)
      for(int j = 0; j < width; ++j)
        {
          poly_values(i, j)
            = to_BigFloat(interpolated_poly_matrix(i, j).evaluate(x));
        }

    const auto det = to_Boost_Float(El::Determinant(poly_values));
    // Multiply each element by chi, so that det is multiplied by chi^N
    const auto chi = reduced_prefactor.evaluate(x);
    return det * pow(chi, height);
  }

  template <class T> T get_midpoint(const T &a, const T &b)
  {
    ASSERT(a != b, DEBUG_STRING(a), "Points should be different!");

    // Harmonic mean will return 0, so let's use arithmetic mean.
    if(a == T(0) || b == T(0))
      return (a + b) / 2;

    // Rajeev argued that harmonic mean works better in his tests.
    return 2 * a * b / (a + b);
  }

  Boost_Polynomial
  determinant(const Simple_Matrix<Boost_Polynomial> &interpolated_poly_matrix,
              const std::vector<El::BigFloat> &original_sample_points,
              Timers &timers)
  {
    Scoped_Timer timer(timers, "determinant");
    const auto height = interpolated_poly_matrix.Height();
    const auto width = interpolated_poly_matrix.Width();
    ASSERT_EQUAL(height, width);

    // Trivial case: determinant of a 1x1 matrix
    if(height == 1)
      return interpolated_poly_matrix(0, 0);

    ASSERT(!original_sample_points.empty());
    // Max degree of element
    const int element_degree = original_sample_points.size() - 1;
    // Degree of determinant
    const int det_degree = element_degree * height;

    // Number of sampling points to define polynomial determinant
    const int det_num_points = det_degree + 1;

    // Sample points for resulting determinant polynomial
    std::vector<El::BigFloat> det_sample_points;
    det_sample_points.reserve(det_num_points);

    // Add (height - 1) evenly spaced points between each pair of adjacent sample points
    // In total, the number of points is
    // num_points + (height - 1) * (num_points - 1) = height * degree + 1 = det_degree + 1
    for(size_t i = 0; i + 1 < original_sample_points.size(); i++)
      {
        const auto &x = original_sample_points.at(i);
        const auto &x_next = original_sample_points.at(i + 1);
        const El::BigFloat delta = (x_next - x) / height;
        for(size_t k = 0; k < height; ++k)
          {
            det_sample_points.emplace_back(x + delta * k);
          }
      }
    det_sample_points.emplace_back(original_sample_points.back());

    ASSERT_EQUAL(det_sample_points.size(), det_num_points);

    std::vector<El::BigFloat> det_samples;
    det_samples.reserve(det_num_points);

    {
      El::Matrix<El::BigFloat> m(height, width);
      for(const auto &x : det_sample_points)
        {
          const Boost_Float xx = to_Boost_Float(x);
          for(int i = 0; i < height; ++i)
            for(int j = 0; j < width; ++j)
              {
                m(i, j)
                  = to_BigFloat(interpolated_poly_matrix(i, j).evaluate(xx));
              }

          det_samples.emplace_back(El::Determinant(m));
        }
    }

    Scoped_Timer interpolate_timer(timers, "interpolate");
    return interpolate(det_sample_points, det_samples);
  }

}

namespace
{
  // A local minimum of det(c-B.y) (or x=0) and its depth for one zero test.
  // It is a zero if depth < threshold, or, if squared, depth < threshold^2
  // (geometricMean's two-sided ratio, compared as in SDPB 3.1.0).
  struct Zero_Candidate
  {
    El::BigFloat x;
    Boost_Float depth;
    bool squared = false;
  };
}

static std::vector<Zero_Candidate>
find_zero_candidates(const El::Matrix<El::BigFloat> &c_minus_By_block,
                     const PVM_Info &pvm, const Zero_Test &zero_test,
                     const El::BigFloat &max_zero,
                     const El::BigFloat &min_zero_distance, Timers &timers)
{
  // Regular case: polynomial matrix constraints.
  // First, we divide (c-B.y) by sample scalings and reduced_prefactor,
  // so that it corresponds to pure polynomials
  // and can be interpolated accordingly.
  // After that, we find minima of the determinant P(x)
  // and compute, for each minimum, its depth for each requested zero test
  // (see zero_depth.hxx and Zero_Test.hxx).
  ASSERT(pvm.sample_points.size() > 1);

  const auto interpolated_poly_matrix
    = get_interpolated_polynomial_matrix(c_minus_By_block, pvm, timers);
  const auto det
    = determinant(interpolated_poly_matrix, pvm.sample_points, timers);
  const auto [critical_points, all_minima]
    = find_real_positive_critical_points_and_minima_sorted(
      det, min_zero_distance, timers);
  std::vector<El::BigFloat> minima;
  for(auto &x : all_minima)
    {
      // Remove large zeros
      if(max_zero > 0 && x > max_zero)
        {
          PRINT_WARNING("block_", pvm.block_index,
                        ": ignore large zero at x=", x);
          break;
        }
      minima.push_back(x);
    }

  // NB: critical points are strictly positive,
  // so x=0 is always a boundary candidate, not a minimum of P.
  if(minima.empty() || minima.front() > 0)
    {
      // We should always check x=0, even if MPSolve didn't find a root there
      minima.insert(minima.begin(), 0);
    }

  // det(c-B.y) = P(x) * chi(x)^dim
  const auto eval = [&](const El::BigFloat &x) {
    return eval_determinant(interpolated_poly_matrix, pvm.reduced_prefactor,
                            to_Boost_Float(x));
  };

  // Entry polynomials of M = (c-B.y)/prefactor and their first two derivatives
  const auto height = interpolated_poly_matrix.Height();
  const auto prime = [](const Boost_Polynomial &p) {
    return p.size() > 1 ? p.prime() : Boost_Polynomial({Boost_Float(0)});
  };
  Simple_Matrix<Boost_Polynomial> d1_poly_matrix(height, height),
    d2_poly_matrix(height, height);
  for(size_t i = 0; i < height; ++i)
    for(size_t j = 0; j < height; ++j)
      {
        d1_poly_matrix(i, j) = prime(interpolated_poly_matrix(i, j));
        d2_poly_matrix(i, j) = prime(d1_poly_matrix(i, j));
      }
  const auto eval_matrix
    = [&](const Simple_Matrix<Boost_Polynomial> &poly_matrix,
          const El::BigFloat &x) {
        El::Matrix<El::BigFloat> result(height, height);
        const auto xx = to_Boost_Float(x);
        for(size_t i = 0; i < height; ++i)
          for(size_t j = 0; j < height; ++j)
            result(i, j) = to_BigFloat(poly_matrix(i, j).evaluate(xx));
        return result;
      };
  // If P has no other critical point, compare with the whole range of sample points.
  const El::BigFloat fallback_length = *std::max_element(
    pvm.sample_points.begin(), pvm.sample_points.end());

  // Neighbouring points for the tests comparing with neighbours.
  // x_left and x_right are midpoints between x and the neighbouring minima.
  // If there is only one candidate, we compare it with x/2,
  // or with the first nonzero sample point if x=0.
  // TODO: It's not obvious which point to choose for a single minimum;
  // x/2 is not justified well.
  const auto neighbours = [&](const size_t i) {
    const auto &x = minima.at(i);
    std::optional<El::BigFloat> x_left, x_right;
    if(i > 0)
      x_left = get_midpoint(x, minima.at(i - 1));
    if(i + 1 < minima.size())
      x_right = get_midpoint(x, minima.at(i + 1));
    if(minima.size() == 1)
      {
        auto x_other = x / 2;
        if(x_other == El::BigFloat(0))
          {
            // Special case: if x=0, we take the first nonzero sample point.
            // Note that we have at least two sample points:
            // constant constraints are handled separately.
            x_other = pvm.sample_points.at(0);
            if(x_other == El::BigFloat(0))
              x_other = pvm.sample_points.at(1);
          }
        ASSERT(x_other > 0);
        x_left = x_other;
      }
    return std::make_pair(x_left, x_right);
  };
  const auto check_ratio = [&](const Boost_Float &ratio, const auto &x,
                               const auto &x_other) {
    ASSERT(!isnan(ratio), "Cannot check for zero: det(c-By)=", eval(x),
           " at x=", x, ", det(c-By)=", eval(x_other), " at x=", x_other);
    return ratio;
  };

  std::vector<Zero_Candidate> candidates;
  Scoped_Timer check_minima_timer(timers, "check_minima");
  for(size_t i = 0; i < minima.size(); ++i)
    {
      const auto &x = minima.at(i);
      const bool is_boundary = x == El::BigFloat(0);
      Zero_Candidate candidate{x, 0};
      // TODO: what if y (or its neighbor) is infinite or NaN?
      // This is possible e.g. if x=0 and prefactor has pole at x=0.
      if(zero_test == Zero_Test::curvature)
        {
          const auto length
            = zero_local_length(x, is_boundary, critical_points,
                                min_zero_distance, fallback_length);
          candidate.depth = zero_local_depth(
            eval_matrix(interpolated_poly_matrix, x),
            eval_matrix(d1_poly_matrix, x), eval_matrix(d2_poly_matrix, x),
            length, is_boundary);
        }
      else
        {
          ASSERT(zero_test == Zero_Test::geometric_mean);
          const auto [x_left, x_right] = neighbours(i);
          const auto y = eval(x);
          if(!x_left.has_value() || !x_right.has_value())
            {
              // First or last candidate: compare with one neighbour.
              const auto &x_other = x_left.has_value() ? *x_left : *x_right;
              candidate.depth = check_ratio(y / eval(x_other), x, x_other);
            }
          else
            {
              // y^2/(y_left y_right) < threshold^2
              candidate.depth
                = check_ratio(y * y / eval(*x_left) / eval(*x_right), x,
                              *x_left);
              candidate.squared = true;
            }
        }
      candidates.push_back(candidate);
    }
  return candidates;
}

std::vector<El::BigFloat>
find_zeros(const El::Matrix<El::BigFloat> &c_minus_By_block,
           const PVM_Info &pvm, const Zero_Test &zero_test,
           const Boost_Float &threshold,
           const El::BigFloat &max_zero, const El::BigFloat &min_zero_distance,
           Timers &timers)
{
  Scoped_Timer timer(timers, "find_zeros");
  ASSERT(threshold > 0, DEBUG_STRING(threshold));

  // Special case: constant constraint, isolated zero
  // In this case c-B.y is a constant matrix.
  // If it has a small eigenvalue, then we should report that we found a zero.
  // For convenience, we return zero at x=0
  // (in fact it doesn't depend on x, but spectrum.json format requires to specify zero value).
  // Note that all other zeros will be strictly positive.
  if(pvm.sample_points.size() == 1)
    {
      Scoped_Timer const_timer(timers, "constant_constraint");

      // c - B.y is a vector, we need to reshape it into a (dim x dim) matrix.
      // We reuse get_interpolated_polynomial_matrix() to build it.
      // In this case the interpolation matrix contains 0-degree polynomials:
      // interpolated_poly_matrix[r,s] = (c - B.y)[rs,1] / scale
      // where scale is reduced_sample_scaling at x_0.
      const auto interpolated_poly_matrix
        = get_interpolated_polynomial_matrix(c_minus_By_block, pvm, timers);
      const auto dim = pvm.dim;
      ASSERT_EQUAL(interpolated_poly_matrix.Height(), dim);
      ASSERT_EQUAL(interpolated_poly_matrix.Width(), dim);

      El::Matrix<El::BigFloat> block(dim, dim);
      const auto &x = pvm.sample_points.front();
      ASSERT_EQUAL(pvm.reduced_sample_scalings.size(), 1);
      // Restore the reduced prefactor at x_0, as for the other blocks below
      // (the determinant times reduced_prefactor(x)).  By default this is the
      // reduced sample scaling; pmp2sdp --encodingPoints multiplies the
      // scaling of a degree-0 block by a power of 2 (an equivalent
      // constraint), which must not change this test.
      const El::BigFloat scale = to_BigFloat(pvm.reduced_prefactor.evaluate(
        to_Boost_Float(x), Boost_Float("1e-16")));
      for(size_t i = 0; i < dim; ++i)
        {
          for(size_t j = 0; j < dim; ++j)
            {
              const auto value
                = interpolated_poly_matrix(i, j).evaluate(to_Boost_Float(x));
              // NB: restore scaling removed in get_interpolated_polynomial_matrix()
              block.Set(i, j, to_BigFloat(value) * scale);
            }
        }

      El::Matrix<El::BigFloat> eigenvalues;
      // Parameter tuning - copied from src/sdp_solve/SDP_Solver/run/step/step_length/min_eigenvalue.cxx
      El::HermitianEigCtrl<El::BigFloat> hermitian_eig_ctrl;
      hermitian_eig_ctrl.tridiagEigCtrl.dcCtrl.cutoff = block.Height() / 2 + 1;
      hermitian_eig_ctrl.tridiagEigCtrl.dcCtrl.secularCtrl.maxIterations
        = 16384;

      El::HermitianEig(El::UpperOrLowerNS::LOWER, block, eigenvalues,
                       hermitian_eig_ctrl);
      auto min_eigenvalue = to_Boost_Float(El::Min(eigenvalues));
      ASSERT(min_eigenvalue > -threshold, "All eigenvalues must be positive!",
             DEBUG_STRING(min_eigenvalue), DEBUG_STRING(threshold));
      if(min_eigenvalue < threshold)
        return {0};
      return {};
    }

  std::vector<El::BigFloat> zeros;
  for(const auto &candidate :
      find_zero_candidates(c_minus_By_block, pvm, zero_test, max_zero,
                           min_zero_distance, timers))
    {
      if(candidate.squared ? candidate.depth < threshold * threshold
                           : candidate.depth < threshold)
        zeros.push_back(candidate.x);
    }
  return zeros;
}
