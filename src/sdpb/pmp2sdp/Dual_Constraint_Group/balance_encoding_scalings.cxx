#include "balance_encoding_scalings.hxx"

#include "component_sample.hxx"
#include "sample_bilinear_basis.hxx"
#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/pmp/normalization_or_trivial.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <cmath>

namespace Sdpb
{
namespace
{
// The largest |entry| of a row of [c | B] after its own components v_j, see
// component_sample(), are solved for the normalization n: v_m / n_m and
// v_j - n_j v_m / n_m for j != m
BigFloat
largest_in_row(const Dual_Constraint_Group &group, const size_t pair,
               const size_t k, const std::vector<BigFloat> &normalization,
               const size_t max_index)
{
  const BigFloat constant
    = component_sample(group, pair, max_index, k) / normalization[max_index];
  BigFloat result = Abs(constant);
  for(size_t j = 0; j < normalization.size(); ++j)
    if(j != max_index)
      result = std::max(result, Abs(component_sample(group, pair, j, k)
                                    - normalization[j] * constant));
  return result;
}

// G_k for each encoding point; 1 for a point where all rows are zero
std::vector<BigFloat>
largest_at_points(const Dual_Constraint_Group &group,
                  const std::vector<BigFloat> &normalization)
{
  const size_t max_index = max_normalization_index(normalization);
  const size_t num_pairs = group.dim * (group.dim + 1) / 2;
  std::vector<BigFloat> result(group.num_points, BigFloat(0));
  for(size_t k = 0; k < group.num_points; ++k)
    {
      for(size_t pair = 0; pair < num_pairs; ++pair)
        result[k] = std::max(
          result[k], largest_in_row(group, pair, k, normalization, max_index));
      if(result[k].Sign() == 0)
        result[k] = 1;
    }
  return result;
}

// The exponent is a choice of coordinates specified as a double. Preserve
// the square root for the default. The power itself uses working precision.
BigFloat inverse_power(const BigFloat &G, const double exponent)
{
  if(exponent == 1)
    return BigFloat(1) / G;
  if(exponent == 0.5)
    return BigFloat(1) / Sqrt(G);
  return to_BigFloat(
    Boost_Float(pow(to_Boost_Float(G), Boost_Float(-exponent))));
}
}

void multiply_rows(Dual_Constraint_Group &group,
                   const std::vector<BigFloat> &factors)
{
  const size_t num_points = group.num_points;
  for(size_t row = 0; row < group.constraint_constants.size(); ++row)
    group.constraint_constants[row] *= factors.at(row % num_points);
  auto &values = group.constraint_matrix.values();
  for(size_t i = 0; i < values.size(); ++i)
    values[i] *= factors.at(i % num_points);
}

void balance_encoding_scalings(
  Dual_Constraint_Group &group, Polynomial_Vector_Matrix &m,
  const std::optional<std::vector<BigFloat>> &normalization,
  const double exponent, Balanced_Scalings_Report &report)
{
  if(m.encoding_points.empty())
    return;
  SDPB_ASSERT_EQUAL(m.encoding_scalings.size(), group.num_points);

  const auto largest = largest_at_points(
    group, normalization_or_trivial(normalization,
                                    group.constraint_matrix.Width() + 1));

  std::vector<double> largest_log2;
  std::vector<BigFloat> factors;
  for(const auto &G : largest)
    {
      largest_log2.push_back(log2_abs(G));
      factors.push_back(inverse_power(G, exponent));
    }
  const auto [min, max]
    = std::minmax_element(largest_log2.begin(), largest_log2.end());
  ++report.num_blocks;
  report.max_spread_log10
    = std::max(report.max_spread_log10, (*max - *min) * std::log10(2.0));

  multiply_rows(group, factors);
  for(size_t k = 0; k < group.num_points; ++k)
    m.encoding_scalings[k] *= factors[k];
  group.bilinear_bases = sample_basis_at_encoding_points(m);
}
}
