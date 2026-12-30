#include "Closed_Interval.hxx"
#include "sampling.hxx"

#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/math/constants/constants.hpp>

#include <algorithm>
#include <utility>

namespace Sdpb
{
namespace
{
BigFloat endpoint(const std::string &text)
{
  BigFloat value;
  SDPB_ASSERT(text.find('\0') == std::string::npos
                && mpf_set_str(value.gmp_float.get_mpf_t(), text.c_str(), 10)
                     == 0,
              "Expected a finite decimal interval endpoint, found ", text);
  return value;
}
}

Closed_Interval::Closed_Interval(Endpoints endpoints,
                                 const Polynomial_Basis basis)
    : input(std::move(endpoints)),
      basis(basis),
      a(endpoint(input.lower)),
      b(endpoint(input.upper))
{
  SDPB_ASSERT(a < b, "domain.interval requires a < b, found [", input.lower,
              ", ", input.upper, "] at the conversion precision");
}

const char *Closed_Interval::basis_name() const
{
  switch(basis)
    {
    case Polynomial_Basis::monomial: return "monomial";
    case Polynomial_Basis::chebyshev: return "chebyshev";
    }
  SDPB_LOGIC_ERROR("Unknown polynomial basis");
}

BigFloat Closed_Interval::coordinate(const BigFloat &x) const
{
  return ((x - a) - (b - x)) / (b - a);
}

std::vector<BigFloat> Closed_Interval::sample_points_or_default(
  const size_t count, const std::optional<std::vector<BigFloat>> &given) const
{
  std::vector<BigFloat> result;
  if(given)
    result = *given;
  else if(count > 0)
    {
      // Roots of T_count, in increasing order.
      const Boost_Float angle
        = boost::math::constants::pi<Boost_Float>() / (2 * count);
      for(size_t k = 0; k < count; ++k)
        result.push_back(
          a + (b - a) * to_BigFloat((1 - cos((2 * k + 1) * angle)) / 2));
    }
  check_sample_points(result, count);
  for(const auto &x : result)
    SDPB_ASSERT(x >= a && x <= b, "samplePoints must lie in [", a, ", ", b,
                "]");
  return result;
}

Damped_Rational Closed_Interval::prefactor_or_default(
  const std::optional<Damped_Rational> &given) const
{
  if(!given)
    return {1, 1, {}};
  const auto &prefactor = *given;
  SDPB_ASSERT(prefactor.constant > 0 && prefactor.base > 0,
              "Expected positive prefactor constant and base on [", a, ", ", b,
              "]");
  const Boost_Float lower(input.lower);
  const Boost_Float upper(input.upper);
  size_t above = 0;
  for(const auto &pole : prefactor.poles)
    {
      SDPB_ASSERT(pole < lower || pole > upper, "Prefactor pole ", pole,
                  " on the closed interval [", a, ", ", b, "]");
      if(pole > upper)
        ++above;
    }
  SDPB_ASSERT(above % 2 == 0, "Negative prefactor on the interval with ",
              above, " poles above ", b);
  return prefactor;
}

std::array<BigFloat, 2>
Closed_Interval::weights(const size_t degree, const BigFloat &x) const
{
  // Markov-Lukacs: the two matrix sums of squares have degrees at
  // most (2d, 2d-2) for degree 2d, and (2d, 2d) for degree 2d+1.
  if(degree % 2 == 0)
    return {BigFloat(1), (x - a) * (b - x)};
  return {x - a, b - x};
}

BigFloat evaluate_polynomial(const Polynomial &polynomial,
                             const Polynomial_Basis basis, const BigFloat &x)
{
  if(basis == Polynomial_Basis::monomial)
    return polynomial(x);

  // Clenshaw's recurrence for T_i, without forming powers of x.
  const auto &c = polynomial.coefficients;
  SDPB_ASSERT(!c.empty());
  BigFloat next = 0, after_next = 0;
  const BigFloat twice_x = 2 * x;
  for(size_t i = c.size() - 1; i > 0; --i)
    {
      const BigFloat current = c[i] + twice_x * next - after_next;
      after_next = next;
      next = current;
    }
  return c[0] + x * next - after_next;
}
}
