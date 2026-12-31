#include "Polynomial_Vector_Matrix.hxx"
#include "sampling.hxx"

#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <boost/math/constants/constants.hpp>
#include <algorithm>
#include <iterator>

namespace Sdpb
{
std::array<Polynomial_Vector, 2>
bilinear_basis(const std::vector<BigFloat> &sample_points,
               const std::vector<BigFloat> &sample_scalings);

// Keep the original order because the values refer to these points.
void check_sample_points(const std::vector<BigFloat> &points,
                         const size_t count)
{
  SDPB_ASSERT(count > 0 && points.size() == count, "Expected ", count,
              " samplePoints, found ", points.size());
  auto sorted = points;
  std::sort(sorted.begin(), sorted.end());
  SDPB_ASSERT(std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end(),
              "samplePoints must be distinct at the conversion precision");
}

namespace
{
void check_weights(const std::vector<BigFloat> &points,
                   const std::vector<BigFloat> &weights, const char *name)
{
  SDPB_ASSERT_EQUAL(weights.size(), points.size(), name);
  for(const auto &weight : weights)
    SDPB_ASSERT(weight > 0, name, " must be positive, found ", weight);
}

int64_t get_max_degree(const Simple_Matrix<Polynomial_Vector> &pvm)
{
  int64_t max_degree = 0;
  for(int i = 0; i < pvm.Height(); ++i)
    for(int j = 0; j < pvm.Width(); ++j)
      for(auto &polynomial : pvm(i, j))
        max_degree = std::max(max_degree, polynomial.degree());
  return max_degree;
}

// We use XXX_or_default() functions instead of std::optional::value_or()
// to prevent unnecessary computation of default value.

Damped_Rational
prefactor_or_default(const std::optional<Damped_Rational> &prefactor_opt,
                     const int64_t max_degree)
{
  if(prefactor_opt.has_value())
    return prefactor_opt.value();

  // For constants, we can use constant prefactor.
  // Otherwise, we need prefactor.base < 1 to ensure integrability
  if(max_degree == 0)
    return {1, 1, {}};

  // NB: we cannot initialize exp_minus_one as a global constant,
  // because we don't know required MPFR precision at that moment.
  // Thus, we do it inside the function.
  const Boost_Float exp_minus_one =
#if (BOOST_VERSION >= 106900)
    boost::math::constants::exp_minus_one<Boost_Float>();
#else
    Boost_Float(1) / boost::math::constants::e<Boost_Float>();
#endif

  // Default prefactor is e^-x
  const Damped_Rational exp_minus_x = {1, exp_minus_one, {}};
  return exp_minus_x;
}

std::vector<BigFloat> sample_points_or_default(
  const std::optional<std::vector<BigFloat>> &sample_points_opt,
  const Damped_Rational &prefactor, const size_t num_points)
{
  if(sample_points_opt.has_value())
    return sample_points_opt.value();

  return to_BigFloat_Vector(sample_points(num_points, prefactor));
}

std::vector<BigFloat> sample_scalings_or_default(
  const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
  const std::vector<BigFloat> &sample_points,
  const Damped_Rational &damped_rational)
{
  if(sample_scalings_opt.has_value())
    return sample_scalings_opt.value();
  return to_BigFloat_Vector(
    sample_scalings(to_Boost_Float_Vector(sample_points), damped_rational));
}

// Equilibrate before normalization. At a common zero limit amplification
// of roundoff to the inverse square root of machine epsilon relative to
// the largest row.
std::vector<BigFloat>
equilibrated_scalings(const Polynomial_Vector_Matrix &matrix,
                      const Closed_Interval &interval)
{
  std::vector<BigFloat> sizes(matrix.sample_points.size(), BigFloat(0));
  for(size_t k = 0; k < sizes.size(); ++k)
    {
      const auto &x = matrix.sample_points.at(k);
      const auto argument
        = interval.polynomial_basis() == Polynomial_Basis::chebyshev
            ? interval.coordinate(x)
            : x;
      // The matrix is symmetric (validate())
      for(size_t r = 0; r < matrix.polynomials.Height(); ++r)
        for(size_t c = r; c < matrix.polynomials.Width(); ++c)
          if(matrix.is_sampled())
            {
              for(const auto &values : matrix.sampled_values.value()(r, c))
                if(!values.empty())
                  sizes[k] = std::max(sizes[k], Abs(values.at(k)));
            }
          else
            for(const auto &p : matrix.polynomials(r, c))
              sizes[k] = std::max(
                sizes[k], Abs(evaluate_polynomial(
                            p, interval.polynomial_basis(), argument)));
    }
  const auto &largest = *std::max_element(sizes.begin(), sizes.end());
  if(largest.Sign() == 0)
    return std::vector<BigFloat>(sizes.size(), BigFloat(1));
  const BigFloat floor = largest * Sqrt(limits::Epsilon<BigFloat>());
  for(auto &size : sizes)
    size = 1 / std::max(size, floor);
  return sizes;
}

// NB: result is truncated to (delta1+1, delta2+1)
std::array<Polynomial_Vector, 2> bilinear_basis_or_default(
  const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt,
  const std::vector<BigFloat> &sample_points,
  const std::vector<BigFloat> &sample_scalings)
{
  if(!bilinear_basis_opt.has_value())
    {
      return bilinear_basis(sample_points, sample_scalings);
    }

  std::array<Polynomial_Vector, 2> basis;
  SDPB_ASSERT(!sample_points.empty());
  const size_t degree = sample_points.size() - 1;

  for(const size_t parity : {0, 1})
    {
      // basis_size = delta + 1
      const size_t basis_size
        = parity == 0 ? degree / 2 + 1 : (degree + 1) / 2;
      const auto &input_basis = bilinear_basis_opt.value()[parity];

      // Check input size.
      if(input_basis.size() < basis_size)
        {
          SDPB_RUNTIME_ERROR("PMP: bilinearBasis_", parity,
                        " size=", input_basis.size(), ", required at least ",
                        basis_size);
        }
      if(input_basis.size() > basis_size)
        {
          SDPB_PRINT_WARNING("PMP: bilinearBasis_", parity,
                        " size=", input_basis.size(),
                        " is too large, only the first ", basis_size,
                        " polynomials will be used");
        }
      basis[parity] = Polynomial_Vector(input_basis.begin(),
                                        input_basis.begin() + basis_size);
    }
  return basis;
}
}

Polynomial_Vector_Matrix::Polynomial_Vector_Matrix(
  Simple_Matrix<Polynomial_Vector> polynomials_in,
  const std::optional<Damped_Rational> &prefactor_opt,
  const std::optional<Damped_Rational> &reduced_prefactor_opt,
  const std::optional<int64_t> &max_num_poles_opt,
  const std::optional<std::vector<BigFloat>> &sample_points_opt,
  const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
  const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
  const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt,
  std::optional<Closed_Interval> interval_in)
    : polynomials(std::move(polynomials_in)), interval(std::move(interval_in))
{
  init(prefactor_opt, reduced_prefactor_opt, max_num_poles_opt,
       get_max_degree(this->polynomials), sample_points_opt,
       sample_scalings_opt, reduced_sample_scalings_opt, bilinear_basis_opt);
}

Polynomial_Vector_Matrix::Polynomial_Vector_Matrix(
  Simple_Matrix<Sampled_Vector> values_in,
  const std::optional<Damped_Rational> &prefactor_opt,
  const std::optional<Damped_Rational> &reduced_prefactor_opt,
  const std::optional<int64_t> &max_num_poles_opt,
  const std::optional<std::vector<BigFloat>> &sample_points_opt,
  const std::optional<int64_t> &num_points_opt,
  const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
  const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
  const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt,
  std::optional<Closed_Interval> interval_in)
    : polynomials(values_in.Height(), values_in.Width()),
      sampled_values(std::move(values_in)),
      interval(std::move(interval_in))
{
  const auto &values = sampled_values.value();
  SDPB_ASSERT(sample_points_opt.has_value() != num_points_opt.has_value(),
              "sampledValues require exactly one of samplePoints, "
              "numSamplePoints");
  SDPB_ASSERT(!num_points_opt || num_points_opt.value() > 0,
              "numSamplePoints must be positive");
  const size_t num_points = sample_points_opt.has_value()
                              ? sample_points_opt->size()
                              : num_points_opt.value();
  SDPB_ASSERT(num_points > 0);
  SDPB_ASSERT(values.Height() > 0 && values.Width() > 0);
  const size_t vector_dim = values(0, 0).size();
  SDPB_ASSERT(vector_dim > 0);
  for(size_t i = 0; i < values.Height(); ++i)
    for(size_t j = 0; j < values.Width(); ++j)
      {
        SDPB_ASSERT_EQUAL(values(i, j).size(), vector_dim,
                          SDPB_DEBUG_STRING(i), SDPB_DEBUG_STRING(j));
        for(const auto &component : values(i, j))
          SDPB_ASSERT(component.empty() || component.size() == num_points,
                      "sampledValues: each component must have one value per "
                      "sample point, or none (identically zero)",
                      SDPB_DEBUG_STRING(i), SDPB_DEBUG_STRING(j),
                      SDPB_DEBUG_STRING(component.size()),
                      SDPB_DEBUG_STRING(num_points));
        polynomials(i, j) = Polynomial_Vector(vector_dim);
      }
  // A prefactor is required unless the block is a constant (one point).
  SDPB_ASSERT(
    interval || prefactor_opt.has_value() || num_points == 1,
    "sampledValues with more than one sample point require a prefactor");
  init(prefactor_opt, reduced_prefactor_opt, max_num_poles_opt,
       static_cast<int64_t>(num_points) - 1, sample_points_opt,
       sample_scalings_opt, reduced_sample_scalings_opt, bilinear_basis_opt);
}

void Polynomial_Vector_Matrix::init(
  const std::optional<Damped_Rational> &prefactor_opt,
  const std::optional<Damped_Rational> &reduced_prefactor_opt,
  const std::optional<int64_t> &max_num_poles_opt, const int64_t max_degree,
  const std::optional<std::vector<BigFloat>> &sample_points_opt,
  const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
  const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
  const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt)
{
  if(interval)
    init_on_interval(prefactor_opt, reduced_prefactor_opt, max_num_poles_opt,
                     max_degree, sample_points_opt, sample_scalings_opt,
                     reduced_sample_scalings_opt, bilinear_basis_opt);
  else
    init_on_half_line(prefactor_opt, reduced_prefactor_opt, max_num_poles_opt,
                      max_degree, sample_points_opt, sample_scalings_opt,
                      reduced_sample_scalings_opt, bilinear_basis_opt);
}

void Polynomial_Vector_Matrix::init_on_interval(
  const std::optional<Damped_Rational> &prefactor_opt,
  const std::optional<Damped_Rational> &reduced_prefactor_opt,
  const std::optional<int64_t> &max_num_poles_opt, const int64_t max_degree,
  const std::optional<std::vector<BigFloat>> &sample_points_opt,
  const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
  const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
  const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt)
{
  SDPB_ASSERT(!reduced_prefactor_opt,
              "reducedPrefactor is unsupported on a closed interval");
  prefactor = interval->prefactor_or_default(prefactor_opt);
  SDPB_ASSERT(!max_num_poles_opt || *max_num_poles_opt < 0
                || static_cast<size_t>(*max_num_poles_opt)
                     >= prefactor.poles.size(),
              "maxNumPoles cannot remove poles on a closed interval");
  reduced_prefactor = prefactor;
  sample_points
    = interval->sample_points_or_default(max_degree + 1, sample_points_opt);
  if(sample_scalings_opt)
    sample_scalings = *sample_scalings_opt;
  else if(!prefactor_opt)
    sample_scalings = equilibrated_scalings(*this, *interval);
  else
    {
      // Regularizing a nearby pole outside the interval could change
      // the denominator's sign.
      for(const auto &x : sample_points)
        sample_scalings.push_back(
          to_BigFloat(prefactor.evaluate(to_Boost_Float(x))));
    }
  // The polynomial identity requires exactly the same input scales
  // on both sides at each point.
  SDPB_ASSERT(
    !reduced_sample_scalings_opt
      || *reduced_sample_scalings_opt == sample_scalings,
    "On an interval reducedSampleScalings must equal sampleScalings");
  reduced_sample_scalings = sample_scalings;
  check_weights(sample_points, sample_scalings, "sampleScalings");
  if(bilinear_basis_opt)
    bilinear_basis = bilinear_basis_or_default(bilinear_basis_opt,
                                               sample_points, sample_scalings);
  validate(max_degree + 1);
}

void Polynomial_Vector_Matrix::init_on_half_line(
  const std::optional<Damped_Rational> &prefactor_opt,
  const std::optional<Damped_Rational> &reduced_prefactor_opt,
  const std::optional<int64_t> &max_num_poles_opt, const int64_t max_degree,
  const std::optional<std::vector<BigFloat>> &sample_points_opt,
  const std::optional<std::vector<BigFloat>> &sample_scalings_opt,
  const std::optional<std::vector<BigFloat>> &reduced_sample_scalings_opt,
  const std::optional<std::array<Polynomial_Vector, 2>> &bilinear_basis_opt)
{
  prefactor = prefactor_or_default(prefactor_opt, max_degree);

  // Set and validate reduced_prefactor
  {
    if(reduced_prefactor_opt.has_value() && !prefactor_opt.has_value())
      SDPB_PRINT_WARNING(
        "reducedPrefactor is specified, but prefactor is not!");
    reduced_prefactor = reduced_prefactor_opt.value_or(prefactor);

    // Leave the rightmost max_num_poles in reduced_prefactor
    const int64_t max_num_poles
      = max_num_poles_opt.has_value() && max_num_poles_opt.value() >= 0
          ? max_num_poles_opt.value()
          : reduced_prefactor.poles.size();
    if(max_num_poles < reduced_prefactor.poles.size())
      {
        // Another reduced prefactor has other sample points, and the values
        // are given at these
        if(sampled_values.has_value())
          SDPB_RUNTIME_ERROR("maxNumPoles=", max_num_poles,
                             " would reduce the reducedPrefactor of a sampled "
                             "block (",
                             reduced_prefactor.poles.size(),
                             " poles) and change its grid");
        auto poles = reduced_prefactor.poles;
        std::sort(poles.begin(), poles.end());
        reduced_prefactor.poles
          = {std::prev(poles.end(), max_num_poles), poles.end()};
      }

    if(reduced_prefactor.poles.size() > prefactor.poles.size())
      {
        SDPB_PRINT_WARNING(
          "reducedPrefactor has more poles than prefactor, the "
          "number of sample points will be increased!\n\t",
          SDPB_DEBUG_STRING(prefactor.poles.size()),
          SDPB_DEBUG_STRING(reduced_prefactor.poles.size()));
      }
  }

  // For a matrix given by its values, max_degree is their number minus one
  const int64_t num_points = sampled_values.has_value()
                               ? max_degree + 1
                               : max_degree + 1
                                   + reduced_prefactor.poles.size()
                                   - prefactor.poles.size();
  SDPB_ASSERT(num_points > 0, SDPB_DEBUG_STRING(num_points),
              SDPB_DEBUG_STRING(max_degree), SDPB_DEBUG_STRING(prefactor),
              SDPB_DEBUG_STRING(reduced_prefactor));

  sample_points = sample_points_or_default(sample_points_opt,
                                           reduced_prefactor, num_points);
  check_sample_points(sample_points, num_points);

  sample_scalings = sample_scalings_or_default(sample_scalings_opt,
                                               this->sample_points, prefactor);

  reduced_sample_scalings = [&] {
    if(reduced_sample_scalings_opt.has_value()
       || reduced_prefactor_opt.has_value()
       || reduced_prefactor.poles.size() != prefactor.poles.size())
      {
        return sample_scalings_or_default(
          reduced_sample_scalings_opt, this->sample_points, reduced_prefactor);
      }
    return sample_scalings;
  }();

  check_weights(sample_points, sample_scalings, "sampleScalings");
  check_weights(sample_points, reduced_sample_scalings,
                "reducedSampleScalings");
  bilinear_basis = bilinear_basis_or_default(bilinear_basis_opt, sample_points,
                                             reduced_sample_scalings);

  validate(num_points);
}

void Polynomial_Vector_Matrix::validate(const int64_t num_points) const
{
  const int64_t degree = num_points - 1;

  if(!interval || !bilinear_basis[0].empty())
    {
      const size_t delta1 = degree / 2;
      SDPB_ASSERT_EQUAL(bilinear_basis[0].size(), delta1 + 1,
                        SDPB_DEBUG_STRING(degree));
      if(degree == 0)
        {
          SDPB_ASSERT_EQUAL(bilinear_basis[1].size(), 0);
        }
      else
        {
          const size_t delta2 = (degree + 1) / 2 - 1;
          SDPB_ASSERT_EQUAL(bilinear_basis[1].size(), delta2 + 1,
                            SDPB_DEBUG_STRING(degree));
        }

      if(interval)
        for(const auto &basis : bilinear_basis)
          for(size_t i = 0; i < basis.size(); ++i)
            {
              // Degree i guarantees a spanning basis. A larger degree can
              // invalidate interpolation of the weighted squares.
              const auto &c = basis.at(i).coefficients;
              SDPB_ASSERT(
                c.size() > i && c.at(i).Sign() != 0
                  && std::all_of(c.begin() + i + 1, c.end(),
                                 [](const auto &v) { return v.Sign() == 0; }),
                "On an interval bilinearBasis polynomial ", i,
                " must have degree ", i);
            }
    }

  SDPB_ASSERT_EQUAL(polynomials.Height(), polynomials.Width());

  if(sampled_values.has_value())
    {
      const auto &values = sampled_values.value();
      for(size_t i = 0; i < values.Height(); ++i)
        for(size_t j = 0; j < i; ++j)
          SDPB_ASSERT(values(i, j) == values(j, i), SDPB_DEBUG_STRING(i),
                      SDPB_DEBUG_STRING(j));
      return;
    }

  // TODO check if this is fast enough
  for(int i = 0; i < polynomials.Height(); ++i)
    for(int j = 0; j < polynomials.Width(); ++j)
      {
        if(i == j)
          continue;
        SDPB_ASSERT_EQUAL(polynomials(i, j), polynomials(j, i), SDPB_DEBUG_STRING(i),
                     SDPB_DEBUG_STRING(j));
      }
}
}
