#include "Normalized_Polynomials.hxx"

#include "sdpb/pmp/max_normalization_index.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>

namespace Sdpb
{
Normalized_Polynomials::Normalized_Polynomials(
  const Polynomial_Vector_Matrix &m,
  const std::vector<BigFloat> *normalization)
    : polynomials(m.polynomials), normalization(normalization)
{
  SDPB_ASSERT(!m.is_sampled(), "The block is given by values, "
                               "not by polynomials");
  if(normalization == nullptr)
    return;
  SDPB_ASSERT_EQUAL(vector_dim(), normalization->size());
  max_index = max_normalization_index(*normalization);
  constants.reserve(dim() * dim());
  for(size_t c = 0; c < dim(); ++c)
    for(size_t r = 0; r < dim(); ++r)
      constants.push_back(polynomials(r, c).at(max_index)
                          / normalization->at(max_index));
}

const Polynomial *
Normalized_Polynomials::stored(const size_t r, const size_t c,
                               const size_t n) const
{
  if(normalization == nullptr)
    return &polynomials(r, c).at(n);
  return n == 0 ? &constants.at(r + c * dim()) : nullptr;
}

size_t Normalized_Polynomials::input_index(const size_t n) const
{
  return n - 1 < max_index ? n - 1 : n;
}

size_t Normalized_Polynomials::size(const size_t r, const size_t c,
                                    const size_t n) const
{
  if(const auto *p = stored(r, c, n))
    return p->coefficients.size();
  return std::max(polynomials(r, c).at(input_index(n)).coefficients.size(),
                  constants.at(r + c * dim()).coefficients.size());
}

BigFloat
Normalized_Polynomials::coefficient(const size_t r, const size_t c,
                                    const size_t n, const size_t d) const
{
  const size_t i = input_index(n);
  const auto &p = polynomials(r, c).at(i).coefficients;
  const auto &constant = constants.at(r + c * dim()).coefficients;
  BigFloat result = d < p.size() ? p[d] : BigFloat(0);
  if(d < constant.size())
    result -= normalization->at(i) * constant[d];
  return result;
}

const Polynomial &
Normalized_Polynomials::get(const size_t r, const size_t c, const size_t n,
                            Polynomial &scratch) const
{
  if(const auto *p = stored(r, c, n))
    return *p;
  scratch.coefficients.resize(size(r, c, n));
  for(size_t d = 0; d < scratch.coefficients.size(); ++d)
    scratch.coefficients[d] = coefficient(r, c, n, d);
  return scratch;
}

bool Normalized_Polynomials::is_zero(const size_t r, const size_t c,
                                     const size_t n) const
{
  if(const auto *p = stored(r, c, n))
    return std::all_of(p->coefficients.begin(), p->coefficients.end(),
                       [](const BigFloat &x) { return x.Sign() == 0; });
  for(size_t d = 0; d < size(r, c, n); ++d)
    if(coefficient(r, c, n, d).Sign() != 0)
      return false;
  return true;
}
}
