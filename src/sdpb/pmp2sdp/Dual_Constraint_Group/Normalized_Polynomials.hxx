#pragma once

#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"

namespace Sdpb
{
// The polynomial vectors of a block after its program's normalization n is
// solved for one component of the functional (from (3.1) to (2.2) in the
// SDPB manual). With m the index of the largest |n_i|:
//
//   p'_0 = p_m / n_m,  and p'_1, p'_2, ... = p_i - n_i p'_0 for the i != m
//   in their order.
//
// A p'_i is as long as p'_0 even where p_i is zero, so storing them all takes
// several times the memory of the p_i. Only the p'_0 are stored, and any
// other p'_i is formed when it is read.
//
// Without a normalization, or with n = (1, 0, ..., 0): p' = p.
class Normalized_Polynomials
{
public:
  // normalization: nullptr for n = (1, 0, ..., 0).
  // Refers to m and to the normalization, which must outlive this.
  Normalized_Polynomials(const Polynomial_Vector_Matrix &m,
                         const std::vector<BigFloat> *normalization);

  [[nodiscard]] size_t dim() const { return polynomials.Height(); }
  // The length of each polynomial vector
  [[nodiscard]] size_t vector_dim() const { return polynomials(0, 0).size(); }

  // The number of coefficients of p'_n of the matrix entry (r, c)
  [[nodiscard]] size_t size(size_t r, size_t c, size_t n) const;
  // p'_n of the entry (r, c): formed in scratch, unless it is stored
  const Polynomial &
  get(size_t r, size_t c, size_t n, Polynomial &scratch) const;
  // Whether p'_n of the entry (r, c) is identically zero
  [[nodiscard]] bool is_zero(size_t r, size_t c, size_t n) const;

private:
  const Simple_Matrix<Polynomial_Vector> &polynomials;
  const std::vector<BigFloat> *normalization;
  // With a normalization: m, and the p'_0 of each entry (r + c * dim)
  size_t max_index = 0;
  std::vector<Polynomial> constants;

  // Without a stored p'_n, p_n itself; nullptr if p'_n is not stored
  [[nodiscard]] const Polynomial *stored(size_t r, size_t c, size_t n) const;
  // i for n > 0
  [[nodiscard]] size_t input_index(size_t n) const;
  // Coefficient d of p'_n of the entry (r, c), n > 0
  [[nodiscard]] BigFloat
  coefficient(size_t r, size_t c, size_t n, size_t d) const;
};
}
