#pragma once

#include "Closed_Interval.hxx"
#include "Polynomial.hxx"
#include "sdpb/sdpb_util/Damped_Rational.hxx"
#include "sdpb/sdpb_util/Simple_Matrix.hxx"

#include <optional>

namespace Sdpb
{
// Values of one vector of polynomials \vec P^{rs} at the sample points:
// values[n][k] = P^{rs}_n(x_k). values[n] is empty if P^{rs}_n is identically
// zero.
using Sampled_Vector = std::vector<std::vector<BigFloat>>;

// Let M(x) be a matrix whose entries are vectors of polynomials:
//
//   M(x) = ( \vec P^{00}(x) ... \vec P^{m0}(x) )
//          ( ...                               )
//          ( \vec P^{0n}(x) ... \vec P^{mn}(x) )
//
// where each vector has length N+1:
//
//   \vec P^{rs}(x) = (P^{rs}_{-1}(x), P^{rs}_0, ... , P^{rs}_{N-1}(x))
//
// Consider a vector y = (y_0, ..., y_{N-1}) of length N, and let
// (1,y) denote the vector of length N+1 whose components are 1,
// followed by the components of y.  As explained in the manual, the
// constraint
//
//   (1,y) . M(x) is positive semidefinite
//
// is equivalent to a Dual_Constraint_Group
//
//   Tr(A_p Y) + (B y)_p = c_p
//
// A Polynomial_Vector_Matrix contains the data needed to construct this
// Dual_Constraint_Group.
// It also may contain Damped_Rational prefactor
struct Polynomial_Vector_Matrix
{
  // The label that the input gives to the constraint; empty if it gives none
  std::string label;

  // TODO: This is actually a symmetric matrix (dim x dim) of a vector
  // of polynomials.  So we should use a proper symmetric matrix class.
  Simple_Matrix<Polynomial_Vector> polynomials;

  // If set, the matrix is given by its values at the sample points, and
  // polynomials has its shape only: vectors of the right length, of
  // polynomials that must not be evaluated.
  std::optional<Simple_Matrix<Sampled_Vector>> sampled_values;

  std::optional<Closed_Interval> interval;
  Damped_Rational prefactor;
  Damped_Rational reduced_prefactor;

  // A list of real numbers x_k (0 <= k <= degree(M)) at which to
  // sample M(x) to construct the v_{b,k}.
  std::vector<BigFloat> sample_points;

  // A list of real numbers s_k (0 <= k <= degree(M)) to scale M(x_k)
  // and the corresponding v_{b,k}.
  std::vector<BigFloat> sample_scalings;
  std::vector<BigFloat> reduced_sample_scalings;

  // For an interval with no supplied bases these stay empty. The
  // orthonormal rows are formed directly at the points.
  // bilinearBasis[m] = q_m(x) (0 <= m <= degree/2), where q_m is a
  // polynomial with degree deg(q_m) = m.
  std::array<Polynomial_Vector, 2> bilinear_basis;

  // The points and scalings at which the SDP is written, for B, c and the
  // bilinear bases (encoding_points.hxx). Empty: the sample points.
  std::vector<BigFloat> encoding_points;
  std::vector<BigFloat> encoding_scalings;
  // If pmp2sdp changed the encoding scalings from those that come with the
  // points (for the start of a feasibility problem, or to those of the SDP of
  // --workingBasisFrom): the new ones divided by the old ones. Written to
  // pmp_info.json as "startMeasureFactors".
  std::vector<BigFloat> encoding_scaling_factors;

  Polynomial_Vector_Matrix(
    Simple_Matrix<Polynomial_Vector> polynomials,
    const std::optional<Damped_Rational> &prefactor_opt,
    const std::optional<Damped_Rational> &reduced_prefactor_opt,
    const std::optional<int64_t> &max_num_poles_opt,
    const std::optional<std::vector<BigFloat>> &sample_points_opt,
    const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
    const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
    const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt,
    std::optional<Closed_Interval> interval = std::nullopt) noexcept(false);

  // From the values at the sample points. These are given, or they are the
  // default ones of the reduced prefactor, num_points_opt of them.
  Polynomial_Vector_Matrix(
    Simple_Matrix<Sampled_Vector> values,
    const std::optional<Damped_Rational> &prefactor_opt,
    const std::optional<Damped_Rational> &reduced_prefactor_opt,
    const std::optional<int64_t> &max_num_poles_opt,
    const std::optional<std::vector<BigFloat>> &sample_points_opt,
    const std::optional<int64_t> &num_points_opt,
    const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
    const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
    const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt,
    std::optional<Closed_Interval> interval = std::nullopt) noexcept(false);

  [[nodiscard]] bool is_sampled() const { return sampled_values.has_value(); }

  void validate(int64_t num_points) const;

private:
  // The part that both constructors have in common, after the polynomials or
  // their values are set
  void init(
    const std::optional<Damped_Rational> &prefactor_opt,
    const std::optional<Damped_Rational> &reduced_prefactor_opt,
    const std::optional<int64_t> &max_num_poles_opt, int64_t max_degree,
    const std::optional<std::vector<BigFloat>> &sample_points_opt,
    const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
    const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
    const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt);
  void init_on_interval(
    const std::optional<Damped_Rational> &prefactor_opt,
    const std::optional<Damped_Rational> &reduced_prefactor_opt,
    const std::optional<int64_t> &max_num_poles_opt, int64_t max_degree,
    const std::optional<std::vector<BigFloat>> &sample_points_opt,
    const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
    const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
    const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt);
  void init_on_half_line(
    const std::optional<Damped_Rational> &prefactor_opt,
    const std::optional<Damped_Rational> &reduced_prefactor_opt,
    const std::optional<int64_t> &max_num_poles_opt, int64_t max_degree,
    const std::optional<std::vector<BigFloat>> &sample_points_opt,
    const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
    const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
    const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt);
};
}
