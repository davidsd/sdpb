#include "sdpb/pmp/encoding_points.hxx"

#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/math/constants/constants.hpp>

#include <algorithm>
#include <cmath>

namespace Sdpb
{
namespace
{
std::vector<Boost_Float> pole_magnitudes(const Damped_Rational &prefactor)
{
  std::vector<Boost_Float> magnitudes;
  for(const auto &p : prefactor.poles)
    {
      SDPB_ASSERT(p <= 0, "All poles must be less or equal to zero!",
                  SDPB_DEBUG_STRING(p), SDPB_DEBUG_STRING(prefactor));
      magnitudes.push_back(-p);
    }
  std::sort(magnitudes.begin(), magnitudes.end());
  return magnitudes;
}
}

BigFloat encoding_points_scale(const Damped_Rational &reduced_prefactor)
{
  const auto magnitudes = pole_magnitudes(reduced_prefactor);
  const Boost_Float a = magnitudes.empty()
                          ? Boost_Float(10)
                          : magnitudes.at(magnitudes.size() / 2);
  SDPB_ASSERT(a > 0,
              "--encodingPoints poleQuadrature: the median pole is at x = "
              "0, which sets no scale for the encoding points",
              SDPB_DEBUG_STRING(reduced_prefactor));
  return to_BigFloat(a);
}

Encoding_Points
pole_quadrature_encoding_points(const Damped_Rational &reduced_prefactor,
                                const size_t num_points, const BigFloat &scale)
{
  SDPB_ASSERT(num_points > 0);
  SDPB_ASSERT(scale > 0, SDPB_DEBUG_STRING(scale));
  const Boost_Float a = to_Boost_Float(scale);
  const Boost_Float pi = boost::math::constants::pi<Boost_Float>();

  std::vector<Boost_Float> q;
  int64_t e = static_cast<int64_t>(num_points);
  for(const auto &m : pole_magnitudes(reduced_prefactor))
    if(m > 0)
      {
        q.push_back(m);
        --e;
      }
  SDPB_ASSERT(e >= 0,
              "--encodingPoints poleQuadrature: more nonzero kept poles than "
              "points",
              SDPB_DEBUG_STRING(q.size()), SDPB_DEBUG_STRING(num_points));

  // N_g and its derivative, in working precision
  const auto N = [&](const Boost_Float &x) {
    Boost_Float s = e * atan(sqrt(x / a));
    for(const auto &qi : q)
      s += atan(sqrt(x / qi));
    return Boost_Float(2 * s / pi);
  };
  std::vector<Boost_Float> sqrt_q;
  for(const auto &qi : q)
    sqrt_q.push_back(sqrt(qi));
  const auto dN = [&](const Boost_Float &x) {
    Boost_Float s = e * sqrt(a) / (x + a);
    for(size_t i = 0; i < q.size(); ++i)
      s += sqrt_q[i] / (x + q[i]);
    return Boost_Float(s / (pi * sqrt(x)));
  };
  const auto P_g = [&](const Boost_Float &x) {
    Boost_Float g = pow(x + a, e);
    Boost_Float s = e * sqrt(a) / (x + a);
    for(size_t i = 0; i < q.size(); ++i)
      {
        g *= x + q[i];
        s += sqrt_q[i] / (x + q[i]);
      }
    return Boost_Float(g * s / pi);
  };
  // A start in double precision, by bisection in log(x)
  std::vector<double> qd;
  for(const auto &qi : q)
    qd.push_back(static_cast<double>(log(qi)));
  const double log_a = static_cast<double>(log(a));
  const auto N_double = [&](const double log_x) {
    double s = e * std::atan(std::exp(0.5 * (log_x - log_a)));
    for(const auto &lq : qd)
      s += std::atan(std::exp(0.5 * (log_x - lq)));
    return 2 * s / M_PI;
  };

  const auto digits2 = Boost_Float::default_precision() * std::log2(10.0);
  Encoding_Points result;
  for(size_t k = 0; k < num_points; ++k)
    {
      const double target = k + 0.5;
      double lo = -1400, hi = 1400;
      for(int it = 0; it < 200; ++it)
        {
          const double mid = 0.5 * (lo + hi);
          (N_double(mid) < target ? lo : hi) = mid;
        }
      Boost_Float x = exp(Boost_Float(0.5 * (lo + hi)));
      const Boost_Float target_bf = Boost_Float(2 * k + 1) / 2;
      bool converged = false;
      Boost_Float N_x = N(x);
      for(int it = 0; it < 64 && !converged; ++it)
        {
          const Boost_Float dx = (N_x - target_bf) / dN(x);
          x -= dx;
          SDPB_ASSERT(x > 0,
                      "--encodingPoints poleQuadrature: Newton left "
                      "the half-line",
                      SDPB_DEBUG_STRING(k));
          // Converged when the step is at the working precision, or when
          // N(x) is (the far points' relative accuracy is limited by
          // x N'(x), which is small there).
          converged = abs(dx) <= x * pow(Boost_Float(2), -digits2 + 8);
          if(!converged)
            {
              N_x = N(x);
              converged = abs(N_x - target_bf)
                          <= num_points * pow(Boost_Float(2), -digits2 + 8);
            }
        }
      SDPB_ASSERT(converged,
                  "--encodingPoints poleQuadrature: Newton did not converge",
                  SDPB_DEBUG_STRING(k));
      result.points.push_back(to_BigFloat(x));
      result.scalings.push_back(to_BigFloat(Boost_Float(1 / P_g(x))));
    }
  for(size_t k = 1; k < num_points; ++k)
    SDPB_ASSERT(result.points[k] > result.points[k - 1], SDPB_DEBUG_STRING(k));
  return result;
}

void set_encoding_points(Polynomial_Vector_Matrix &m,
                         Encoding_Points encoding_points)
{
  auto &[points, scalings] = encoding_points;
  const size_t num_points = m.sample_points.size();
  SDPB_ASSERT_EQUAL(points.size(), num_points,
                    "the number of encoding points must be the number of "
                    "approximation points");
  SDPB_ASSERT_EQUAL(scalings.size(), num_points);
  for(size_t k = 0; k < num_points; ++k)
    {
      SDPB_ASSERT(points.at(k) >= 0, "encoding points must be on x >= 0",
                  SDPB_DEBUG_STRING(k), SDPB_DEBUG_STRING(points.at(k)));
      SDPB_ASSERT(scalings.at(k) > 0, "encoding scalings must be positive",
                  SDPB_DEBUG_STRING(k), SDPB_DEBUG_STRING(scalings.at(k)));
    }
  {
    auto sorted = points;
    std::sort(sorted.begin(), sorted.end());
    for(size_t k = 1; k < num_points; ++k)
      SDPB_ASSERT(sorted.at(k) != sorted.at(k - 1),
                  "encoding points must be distinct", SDPB_DEBUG_STRING(k));
  }
  m.encoding_points = std::move(points);
  m.encoding_scalings = std::move(scalings);
}

void keep_sample_points(Polynomial_Vector_Matrix &m)
{
  SDPB_ASSERT(m.interval.has_value());
  m.encoding_points = m.sample_points;
  m.encoding_scalings = m.sample_scalings;
}
}
