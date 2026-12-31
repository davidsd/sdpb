#pragma once

#include "Polynomial.hxx"
#include "sdpb/sdpb_util/Damped_Rational.hxx"

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace Sdpb
{
enum class Polynomial_Basis
{
  monomial,
  chebyshev
};

// A matrix without an interval is positive on the half-line x >= 0.
// Keep the input digits for the problem record, independent of the
// precision at which a particular SDP is written.
class Closed_Interval
{
public:
  struct Endpoints
  {
    std::string lower, upper;
  };

  explicit Closed_Interval(Endpoints endpoints, Polynomial_Basis basis
                                                = Polynomial_Basis::monomial);

  [[nodiscard]] const Endpoints &endpoints() const { return input; }
  [[nodiscard]] Polynomial_Basis polynomial_basis() const { return basis; }
  [[nodiscard]] const char *basis_name() const;

  // Coordinate on [-1,1] for Chebyshev evaluation and orthogonalization.
  [[nodiscard]] BigFloat coordinate(const BigFloat &x) const;
  // Those given, if they fit the interval; else this throws
  [[nodiscard]] std::vector<BigFloat> sample_points_or_default(
    size_t count, const std::optional<std::vector<BigFloat>> &given) const;
  [[nodiscard]] Damped_Rational
  prefactor_or_default(const std::optional<Damped_Rational> &given) const;
  [[nodiscard]] std::array<BigFloat, 2>
  weights(size_t degree, const BigFloat &x) const;

private:
  Endpoints input;
  Polynomial_Basis basis;
  BigFloat a, b;
};

// Evaluate in powers of x or in T_i(x). For the latter, x is already
// the coordinate on [-1,1]. The constant coefficient has full weight.
[[nodiscard]] BigFloat
evaluate_polynomial(const Polynomial &polynomial, Polynomial_Basis basis,
                    const BigFloat &x);
}
