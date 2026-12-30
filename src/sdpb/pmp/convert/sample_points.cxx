#include "sdpb/sdpb_util/Damped_Rational.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/ostream/ostream_vector.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <boost/math/constants/constants.hpp>

#include <vector>

namespace Sdpb
{
// TODO add comments describing sampling algorithm and its rationale.

// TODO choose better threshold and/or make it configurable
#define SMALL_POLE_THRESHOLD Boost_Float("1e-10")

namespace
{
// acos(1 - 2t) for t = x / (x + y), where x, y >= 0.
// Computed as 2 atan2(sqrt(t), sqrt(1 - t)) = 2 atan2(sqrt(x), sqrt(y)).
// acos(1 - 2t) itself loses digits near t = 0 and t = 1
// (up to half of the digits for t = 1, e.g. for p = 0).
Boost_Float acos_1_minus_2t(const Boost_Float &x, const Boost_Float &y)
{
  SDPB_ASSERT(x >= 0 && y >= 0, SDPB_DEBUG_STRING(x), SDPB_DEBUG_STRING(y));
  return 2 * atan2(sqrt(x), sqrt(y));
}

// b equation and its first derivative
std::tuple<Boost_Float, Boost_Float>
b_equation(const size_t &num_points, const Damped_Rational &prefactor,
           const Boost_Float &b)
{
  // bEquation = Sum[1-Sqrt[-p/(bVar-p)],{p,poles}]-1/2 bVar Log[base]-numSamplePoints
  // bEquation' = -(Log[base]/2) + Sum[(p/(-bVar + p))^(3/2)/(2 (-p)), {p, poles}]
  Boost_Float eq = 0;
  Boost_Float eq_deriv = 0;
  for(const auto &p : prefactor.poles)
    {
      eq += 1 - sqrt(-p / (b - p));
      eq_deriv += sqrt(-p) / pow(sqrt(b - p), 3) / 2;
    }
  eq += -b * log(prefactor.base) / 2 - num_points;
  eq_deriv += -log(prefactor.base) / 2;

  SDPB_ASSERT(!isnan(eq) && !isnan(eq_deriv) && !isinf(eq) && !isinf(eq_deriv),
         SDPB_DEBUG_STRING(num_points), SDPB_DEBUG_STRING(prefactor), SDPB_DEBUG_STRING(b),
         SDPB_DEBUG_STRING(eq), SDPB_DEBUG_STRING(eq_deriv));
  return {eq, eq_deriv};
}

Boost_Float
find_b(const size_t &num_points, const Damped_Rational &prefactor)
{
  const auto F = [&](const Boost_Float &b) {
    return b_equation(num_points, prefactor, b);
  };

  // step away from zero to avoid 0/0 in b_equation at p=0
  const Boost_Float min = SMALL_POLE_THRESHOLD;
  // All pole terms in b_equation are >= 0, so the root is <= root_max,
  // with equality only without poles.
  // The root must be inside the bracket: near a bracket boundary,
  // Newton's method converges slowly and stops with half of the digits.
  const Boost_Float root_max = -(2 * num_points / log(prefactor.base));
  const Boost_Float max = 2 * root_max;
  SDPB_ASSERT(min <= root_max, SDPB_DEBUG_STRING(min), SDPB_DEBUG_STRING(root_max),
         SDPB_DEBUG_STRING(num_points), SDPB_DEBUG_STRING(prefactor));

  const Boost_Float guess = root_max;
  // Newton's method converges quadratically,
  // so stopping at half precision gives the root with full precision.
  const auto digits2 = gmp::Precision() / 2;
  return boost::math::tools::newton_raphson_iterate(F, guess, min, max,
                                                    digits2);
}

// Factors of a pole's terms that do not depend on z
struct Pole_Factors
{
  Boost_Float sqrt_ratio; // sqrt(-p / (b - p))
  Boost_Float sqrt_minus_p, sqrt_b_minus_p;
};
std::vector<Pole_Factors>
pole_factors(const Damped_Rational &prefactor, const Boost_Float &b)
{
  std::vector<Pole_Factors> result;
  for(const auto &p : prefactor.poles)
    result.push_back({sqrt(-p / (b - p)), sqrt(-p), sqrt(b - p)});
  return result;
}

// integratedDensity (as function of z) and its derivative
// integratedDensity = Sum[
//    1 /\[Pi] ( ArcCos[1-(2z(b-p))/(b (z-p))]
//    - Sqrt[-p/(b-p)] ArcCos[1-(2 z)/b])
//    ,{p,poles}
//    ]
//    -Log[base]/\[Pi] (Sqrt[(b-z) z]+ b/2 ArcCos[1-(2 z)/b]);
// where we evaluate ArcCos[1-2t] via acos_1_minus_2t():
//   1-(2z(b-p))/(b (z-p)): t = z(b-p) / (z(b-p) + (-p)(b-z))
//   1-(2 z)/b:             t = z / (z + (b-z))
//
// integratedDensity'[z] == Sqrt[b - z]/(\[Pi] Sqrt[z]) (Sum[Sqrt[-p]/(Sqrt[b - p] (z - p)), {p, poles}] - Log[base])
std::tuple<Boost_Float, Boost_Float>
integrated_density(const Damped_Rational &prefactor,
                   const std::vector<Pole_Factors> &factors,
                   const Boost_Float &b, const Boost_Float &z)
{
  SDPB_ASSERT(z <= b, SDPB_DEBUG_STRING(z), SDPB_DEBUG_STRING(b), SDPB_DEBUG_STRING(prefactor));
  const auto pi = boost::math::constants::pi<Boost_Float>();

  // NB: we cannot initialize one_div_pi as a global constant,
  // because we don't know required MPFR precision at that moment.
  // Thus, we do it inside the function.
  const Boost_Float one_div_pi =
#if(BOOST_VERSION >= 107200)
    boost::math::constants::one_div_pi<Boost_Float>();
#else
    Boost_Float(1) / pi;
#endif

  // Factors that are the same for every pole are computed once.
  // The last bits of the points depend on the form of these expressions: how
  // Boost divides by a product, and whether a sum with a product is rounded
  // once or twice.
  const Boost_Float acos_z = acos_1_minus_2t(z, b - z);
  const Boost_Float sqrt_b_minus_z = sqrt(b - z);
  const Boost_Float sqrt_z = sqrt(z);

  Boost_Float density = 0;
  Boost_Float density_deriv = 0;
  for(size_t i = 0; i < prefactor.poles.size(); ++i)
    {
      const auto &p = prefactor.poles[i];
      const auto &f = factors[i];
      const Boost_Float second = f.sqrt_ratio * acos_z;
      density
        += one_div_pi * (acos_1_minus_2t(z * (b - p), -p * (b - z)) - second);
      density_deriv += f.sqrt_minus_p / f.sqrt_b_minus_p / (z - p)
                       * sqrt_b_minus_z / pi / sqrt_z;
    }
  density += -log(prefactor.base) / pi
             * (sqrt((b - z) * z) + b / 2 * Boost_Float(acos_z));
  density_deriv += -log(prefactor.base) * sqrt(b - z) / (pi * sqrt(z));

  SDPB_ASSERT(!isnan(density) && !isnan(density_deriv) && !isinf(density)
           && !isinf(density_deriv),
         SDPB_DEBUG_STRING(prefactor), SDPB_DEBUG_STRING(b), SDPB_DEBUG_STRING(z),
         SDPB_DEBUG_STRING(density), SDPB_DEBUG_STRING(density_deriv));
  return {density, density_deriv};
}

// Solve equation: integrated_density(z) == n + 1/2
// and write root to output[n]
// for n in [n_min..num_points)
void find_bohr_sommerfeld_roots(const Damped_Rational &prefactor,
                                const size_t &n_min,
                                std::vector<Boost_Float> &output)
{
  const auto num_points = output.size();
  SDPB_ASSERT(num_points > 0);
  SDPB_ASSERT(n_min <= num_points, SDPB_DEBUG_STRING(n_min), SDPB_DEBUG_STRING(num_points));

  // No more points needed
  if(n_min == num_points)
    return;

  const auto b = find_b(num_points, prefactor);
  SDPB_ASSERT(b > 0, SDPB_DEBUG_STRING(b), SDPB_DEBUG_STRING(num_points),
         SDPB_DEBUG_STRING(prefactor));

  // integrated_density() grows from (number of zero poles) <= n_min at z=0
  // to num_points at z=b, so all roots are in (0,b).
  // Some roots may be smaller than SMALL_POLE_THRESHOLD,
  // e.g. for poles slightly above the threshold.
  // Newton's method never evaluates integrated_density() at z=min=0.
  Boost_Float min = 0;
  const Boost_Float max = b;
  // See find_b()
  const auto digits2 = gmp::Precision() / 2;
  const auto factors = pole_factors(prefactor, b);

  for(size_t n = n_min; n < num_points; ++n)
    {
      SDPB_ASSERT(min <= max);
      // This guess works well for evenly spaced points
      Boost_Float guess = min + (max - min) / (num_points - n + 1);
      // extra safety measure, for the (unlikely) case of rounding errors:
      guess = std::max(guess, min);
      guess = std::min(guess, max);

      auto F
        = [&](const Boost_Float &z) -> std::tuple<Boost_Float, Boost_Float> {
        const auto [f, f_deriv] = integrated_density(prefactor, factors, b, z);
        return {f - n - 0.5, f_deriv};
      };

      output.at(n) = boost::math::tools::newton_raphson_iterate(
        F, guess, min, max, digits2);
      min = output.at(n);
    }
}
}

std::vector<Boost_Float>
sample_points(const size_t &num_points, const Damped_Rational &prefactor)
{
  if(num_points == 1)
    {
      if(!prefactor.poles.empty())
        {
          SDPB_PRINT_WARNING("Prefactor for a constant constraint has poles: ",
                        SDPB_DEBUG_STRING(prefactor));
        }
      // For constant constraints (degree-0 polynomials),
      // we can choose any sample point, so we choose 0.
      // Usually there will be a constant prefactor = 1,
      // or a default prefactor exp(-x),
      // both leading to trivial sample_scalings={1}.
      return {0};
    }

  // Calculate analytic sample points

  std::vector<Boost_Float> points(num_points);

  // For base>=1, integrals diverge and we cannot get meaningful answer.
  SDPB_ASSERT(prefactor.base > 0 && prefactor.base < 1, SDPB_DEBUG_STRING(prefactor));

  // Number of small points
  size_t num_small_points = std::count_if(
    prefactor.poles.begin(), prefactor.poles.end(), [&](const auto &p) {
      SDPB_ASSERT(p <= 0, "All poles must be less or equal to zero!",
             SDPB_DEBUG_STRING(p));
      return boost::multiprecision::abs(p) <= SMALL_POLE_THRESHOLD;
    });
  num_small_points = std::min(num_small_points, num_points);

  // Fill points[num_small_points..num_points)
  find_bohr_sommerfeld_roots(prefactor, num_small_points, points);

  // Fill points[0..num_small_points) with evenly spaced values
  // from 0 to the first Bohr-Sommerfeld root (or to b)
  auto small_point_end = num_small_points == num_points
                           ? find_b(num_points, prefactor)
                           : points.at(num_small_points);

  SDPB_ASSERT(small_point_end > 0, "Cannot sample points near zero",
         SDPB_DEBUG_STRING(num_points), SDPB_DEBUG_STRING(prefactor),
         SDPB_DEBUG_STRING(num_small_points), SDPB_DEBUG_STRING(small_point_end));
  for(size_t i = 0; i < num_small_points; ++i)
    {
      points.at(i) = small_point_end * i / num_small_points;
    }

  // Sanity check
  for(size_t i = 1; i < num_points; ++i)
    {
      SDPB_ASSERT(points.at(i) > points.at(i - 1), SDPB_DEBUG_STRING(i),
             SDPB_DEBUG_STRING(points.at(i)), SDPB_DEBUG_STRING(points.at(i - 1)),
             SDPB_DEBUG_STRING(num_points), SDPB_DEBUG_STRING(num_small_points),
             SDPB_DEBUG_STRING(prefactor));
    }

  return points;
}
}
