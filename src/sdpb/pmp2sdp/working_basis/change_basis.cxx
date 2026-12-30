#include "change_basis.hxx"

#include "../Pmp2sdp_Parameters.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/pmp/normalization_or_trivial.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace Sdpb
{
namespace
{
// A polynomial evaluated at each point, and the sum of the magnitudes
// of its terms before evaluation. For supplied samples the value itself
// suffices: we take the absolute value when accumulating the products.
struct Samples
{
  Sampled_Vector values, magnitudes;
  size_t evaluation_steps = 0;
};

// Triangle inequality at every step of Clenshaw's recurrence in
// evaluate_polynomial(). This also covers cancellation within T_i(x).
BigFloat clenshaw_magnitude(const Polynomial &p, const BigFloat &radius)
{
  BigFloat next(0), after_next(0);
  for(size_t i = p.coefficients.size() - 1; i > 0; --i)
    {
      const BigFloat current
        = p.coefficients[i] + 2 * radius * next + after_next;
      after_next = next;
      next = current;
    }
  return p.coefficients[0] + radius * next + after_next;
}

Samples
evaluate(const Polynomial_Vector &polynomials, const Polynomial_Basis basis,
         const std::vector<BigFloat> &points)
{
  Samples input;
  input.values.resize(polynomials.size());
  input.magnitudes.resize(polynomials.size());
  const bool monomial = basis == Polynomial_Basis::monomial;
  for(const auto &p : polynomials)
    input.evaluation_steps = std::max(input.evaluation_steps,
                                      size_t(p.degree()) * (monomial ? 2 : 3));
  parallel_for(polynomials.size(), [&](const size_t i) {
    const auto &p = polynomials[i];
    if(p.degree() == 0 && p.coefficients[0].Sign() == 0)
      return;
    auto bound = p;
    for(auto &a : bound.coefficients)
      a.gmp_float = abs(a.gmp_float);
    auto &values = input.values[i];
    auto &magnitudes = input.magnitudes[i];
    values.reserve(points.size());
    magnitudes.reserve(points.size());
    for(const auto &x : points)
      {
        BigFloat radius(x);
        radius.gmp_float = abs(x.gmp_float);
        values.push_back(evaluate_polynomial(p, basis, x));
        magnitudes.push_back(monomial ? bound(radius)
                                      : clenshaw_magnitude(bound, radius));
      }
  });
  return input;
}

struct Cancellation
{
  double bits = 0;
  size_t point = 0;
};

// Round up log2(total / |result|) to whole bits. Compare at the
// working precision: log2(2^101 + 1) rounds to 101 in double precision.
double bits_lost(const BigFloat &total, const BigFloat &result)
{
  if(total.Sign() == 0)
    return 0;
  if(result.Sign() == 0)
    return std::numeric_limits<double>::infinity();
  const auto shift = binary_exponent(total.gmp_float).value()
                     - binary_exponent(result.gmp_float).value();
  if(shift < 0)
    return 0;
  mpf_class scaled = abs(result.gmp_float);
  scaled <<= shift;
  return shift + (scaled < total.gmp_float ? 1 : 0);
}

// Only this component at this point supplies the scale. The other
// components can be constrained to vanish in a feasible functional.
Cancellation dot_products(const Working_Basis::Column &column,
                          const Samples &input, std::vector<BigFloat> &output)
{
  std::vector<BigFloat> absolute(output.size(), BigFloat(0));
  BigFloat product(0);
  for(const auto &[i, t] : column)
    {
      const auto &values = input.values.at(i);
      for(size_t k = 0; k < values.size(); ++k)
        {
          product.gmp_float = t.gmp_float * values[k].gmp_float;
          output[k].gmp_float += product.gmp_float;
          if(!input.magnitudes.empty())
            product.gmp_float = t.gmp_float * input.magnitudes[i][k].gmp_float;
          absolute[k].gmp_float += abs(product.gmp_float);
        }
    }
  Cancellation loss;
  for(size_t k = 0; k < output.size(); ++k)
    {
      const double bits = bits_lost(absolute[k], output[k]);
      if(bits > loss.bits)
        loss = {bits, k};
    }
  return loss;
}

// Apply T^T to the samples of one matrix entry. The caller thread owns
// the output allocation. Each parallel task writes one component.
double
transform(const Samples &input, const Working_Basis &basis,
          const Pmp2sdp_Parameters &parameters, const std::string &where,
          const char *zero_advice, Sampled_Vector &output)
{
  const size_t size = basis.columns.size();
  SDPB_ASSERT_EQUAL(input.values.size(), size);
  output.resize(size);
  for(size_t j = 0; j < size; ++j)
    for(const auto &[i, t] : basis.columns[j])
      if(!input.values.at(i).empty())
        {
          output[j].assign(input.values[i].size(), BigFloat(0));
          break;
        }
  std::vector<Cancellation> losses(size);
  parallel_for(size, [&](const size_t j) {
    losses[j] = dot_products(basis.columns[j], input, output[j]);
  });

  const auto spare = parameters.conversion_precision() - parameters.precision;
  double maximum = 0;
  for(size_t j = 0; j < size; ++j)
    {
      const auto &loss = losses[j];
      // Each term passes through the evaluation, a product and at most
      // column.size() additions. Keep the existing 32 guard bits, or
      // more if the operation count could consume that allowance.
      const auto steps = input.evaluation_steps + 1 + basis.columns[j].size();
      const double guard = std::max(32.0, 4 + std::ceil(std::log2(steps)));
      const auto location = [&]() {
        return BuildString("the change of basis of ", where, ", component ", j,
                           ", sample point ", loss.point);
      };
      SDPB_ASSERT(
        std::isfinite(loss.bits), location(),
        ": nonzero terms summed to zero. If they are meant to cancel, ",
        zero_advice,
        ". Otherwise try more digits in the input "
        "and a larger --workingBasisExtraPrecision.");
      if(parameters.pmp_precision
         && loss.bits > *parameters.pmp_precision - parameters.precision)
        parameters.check_pmp_precision(loss.bits * std::log10(2.0),
                                       location());
      SDPB_ASSERT(
        loss.bits + guard <= spare, location(), ": estimated cancellation ",
        loss.bits, " bits. With ", guard,
        " guard bits, increase --workingBasisExtraPrecision by at least ",
        loss.bits + guard - spare, " bits and check the input precision.");
      maximum = std::max(maximum, loss.bits);
    }
  return maximum * std::log10(2.0);
}

// Evaluation and the basis sum commute. Convert one independent matrix
// entry at a time and release its coefficients before moving to the next.
double transform_block(Polynomial_Vector_Matrix &matrix, const size_t block,
                       const Working_Basis &basis,
                       const Pmp2sdp_Parameters &parameters)
{
  const auto polynomial_basis = matrix.interval
                                  ? matrix.interval->polynomial_basis()
                                  : Polynomial_Basis::monomial;
  auto points = matrix.sample_points;
  if(polynomial_basis == Polynomial_Basis::chebyshev)
    for(auto &x : points)
      x = matrix.interval->coordinate(x);
  const bool sampled = matrix.is_sampled();
  auto &polynomials = matrix.polynomials;
  if(!sampled)
    matrix.sampled_values.emplace(polynomials.Height(), polynomials.Width());
  auto &values = matrix.sampled_values.value();
  double maximum = 0;
  for(size_t c = 0; c < values.Width(); ++c)
    for(size_t r = 0; r <= c; ++r)
      {
        Samples input;
        if(sampled)
          input.values.swap(values(r, c));
        else
          {
            input = evaluate(polynomials(r, c), polynomial_basis, points);
            polynomials(r, c) = Polynomial_Vector(basis.columns.size());
            if(r != c)
              polynomials(c, r) = polynomials(r, c);
          }
        const auto where
          = BuildString("block ", block, ", entry (", r, ", ", c, ")");
        maximum = std::max(
          maximum, transform(input, basis, parameters, where,
                             "omit the cancelling terms if this preserves the "
                             "constraint, or convert without a working basis",
                             values(r, c)));
        if(r != c)
          values(c, r) = values(r, c);
      }
  return maximum;
}

// A vector is a single sample, with no evaluation error.
double
transform_vector(std::vector<BigFloat> &vector, const Working_Basis &basis,
                 const Pmp2sdp_Parameters &parameters, const std::string &name)
{
  Samples input;
  input.values.resize(vector.size());
  for(size_t i = 0; i < vector.size(); ++i)
    if(vector[i].Sign() != 0)
      input.values[i].push_back(vector[i]);
  Sampled_Vector output;
  const double loss = transform(input, basis, parameters, name,
                                "convert without a working basis", output);
  for(size_t j = 0; j < vector.size(); ++j)
    vector[j] = output[j].empty() ? BigFloat(0) : output[j].front();
  return loss;
}
}

Digits_Lost
change_basis(Polynomial_Matrix_Program &pmp, const Working_Basis &basis,
             const Pmp2sdp_Parameters &parameters)
{
  SDPB_ASSERT_EQUAL(basis.columns.size(), pmp.objective.size(),
                    "The basis and the program have different numbers of "
                    "functional components");
  Digits_Lost lost;
  lost.blocks.assign(pmp.num_matrices, 0);
  for(size_t i = 0; i < pmp.matrices.size(); ++i)
    {
      const auto block = pmp.matrix_index_local_to_global.at(i);
      lost.blocks.at(block)
        = transform_block(pmp.matrices[i], block, basis, parameters);
    }
  auto normalization
    = normalization_or_trivial(pmp.normalization, pmp.objective.size());
  lost.vectors
    = transform_vector(normalization, basis, parameters, "normalization");
  pmp.normalization = std::move(normalization);
  lost.vectors
    = std::max(lost.vectors, transform_vector(pmp.objective, basis, parameters,
                                              "objective"));
  return lost;
}
}
