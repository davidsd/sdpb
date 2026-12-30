// Products, Cholesky factors and triangular solves of dense matrices of
// Fixed_Float<L>. All large sums go through residue_product; the recursions
// split in half, so that most of the work is in products with a long inner
// dimension.
#pragma once

#include "sdpb/matrix/kernels/Array.hxx"
#include "sdpb/matrix/kernels/residue_product.hxx"

#include "sdpb/matrix/kernels/Fixed_Float.hxx"

#include <algorithm>
#include <cstddef>

namespace Sdpb::kernels
{

// Below this order a factor or a solve is a loop over dot products
constexpr size_t loop_order = 24;

template <int L> Fixed_Float<L> one()
{
  Fixed_Float<L> r;
  r.mantissa[L - 1] = uint64_t(1) << 63;
  r.exponent = 1;
  return r;
}

template <int L>
Fixed_Float<L> largest_abs(const Array_View<const Fixed_Float<L>> &A)
{
  Fixed_Float<L> result;
  for(size_t j = 0; j < A.width; ++j)
    for(size_t i = 0; i < A.height; ++i)
      if(abs_less(result, A(i, j)))
        result = fabs(A(i, j));
  return result;
}

template <int L>
Array<Fixed_Float<L>> transposed(const Array_View<const Fixed_Float<L>> &A)
{
  Array<Fixed_Float<L>> result(A.width, A.height);
  for(size_t j = 0; j < A.width; ++j)
    for(size_t i = 0; i < A.height; ++i)
      result(j, i) = A(i, j);
  return result;
}

// C := A B
template <int L>
void multiply(const Array_View<const Fixed_Float<L>> &A,
              const Array_View<const Fixed_Float<L>> &B,
              const Array_View<Fixed_Float<L>> &C)
{
  residue_product<L>(
    Residue_Matrix(Residues_Of::rows, digits_with_guard_word<L>, A),
    Residue_Matrix(Residues_Of::columns, digits_with_guard_word<L>, B),
    [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
      C(i, j) = sum;
    });
}

// C := C - A B
template <int L>
void subtract_product(const Array_View<const Fixed_Float<L>> &A,
                      const Array_View<const Fixed_Float<L>> &B,
                      const Array_View<Fixed_Float<L>> &C)
{
  residue_product<L + 1>(
    Residue_Matrix(Residues_Of::rows, digits_with_guard_word<L>, A),
    Residue_Matrix(Residues_Of::columns, digits_with_guard_word<L>, B),
    [&](const size_t i, const size_t j, const Fixed_Float<L + 1> &sum) {
      C(i, j) = kernels::convert<L>(kernels::convert<L + 1>(C(i, j)) - sum);
    });
}

// C := A^T A, with both triangles
template <int L>
void gram_matrix(const Array_View<const Fixed_Float<L>> &A,
                 const Array_View<Fixed_Float<L>> &C)
{
  const Residue_Matrix factor(Residues_Of::columns, digits_with_guard_word<L>,
                              A);
  residue_product<L>(
    factor, factor,
    [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
      C(i, j) = C(j, i) = sum;
    },
    Entries::upper_triangle);
}

// B := T^-1 B, T lower triangular
template <int L>
void solve_lower(const Array_View<const Fixed_Float<L>> &T,
                 const Array_View<Fixed_Float<L>> &B)
{
  const size_t n = T.height;
  if(n <= loop_order)
    {
      for(size_t i = 0; i < n; ++i)
        {
          const Fixed_Float<L> inverse = one<L>() / T(i, i);
          for(size_t j = 0; j < B.width; ++j)
            B(i, j) = subtract_strided_dot<L>(B(i, j), &T(i, 0), T.ld,
                                              B.column(j), 1, int(i))
                      * inverse;
        }
      return;
    }
  const size_t half = n / 2;
  const auto top = B.block(0, 0, half, B.width),
             bottom = B.block(half, 0, n - half, B.width);
  solve_lower<L>(T.block(0, 0, half, half), top);
  subtract_product<L>(T.block(half, 0, n - half, half), top, bottom);
  solve_lower<L>(T.block(half, half, n - half, n - half), bottom);
}

// B := T^-T B, T lower triangular
template <int L>
void solve_lower_transposed(const Array_View<const Fixed_Float<L>> &T,
                            const Array_View<Fixed_Float<L>> &B)
{
  for(size_t i = T.height; i-- > 0;)
    {
      const Fixed_Float<L> inverse = one<L>() / T(i, i);
      const int below = int(T.height - i - 1);
      for(size_t j = 0; j < B.width; ++j)
        B(i, j) = subtract_strided_dot<L>(B(i, j), T.column(i) + i + 1, 1,
                                          B.column(j) + i + 1, 1, below)
                  * inverse;
    }
}

// The lower triangle of A becomes that of its Cholesky factor; the rest is not
// touched. False if a pivot is not positive.
template <int L>
[[nodiscard]] bool cholesky(const Array_View<Fixed_Float<L>> &A)
{
  const size_t n = A.height;
  if(n <= loop_order)
    {
      for(size_t j = 0; j < n; ++j)
        {
          const Fixed_Float<L> pivot = subtract_strided_dot<L>(
            A(j, j), &A(j, 0), A.ld, &A(j, 0), A.ld, int(j));
          if(pivot.is_zero() || pivot.sign)
            return false;
          A(j, j) = sqrt(pivot);
          const Fixed_Float<L> inverse = one<L>() / A(j, j);
          for(size_t i = j + 1; i < n; ++i)
            A(i, j) = subtract_strided_dot<L>(A(i, j), &A(i, 0), A.ld,
                                              &A(j, 0), A.ld, int(j))
                      * inverse;
        }
      return true;
    }
  const size_t half = n / 2, rest = n - half;
  const auto corner = A.block(0, 0, half, half),
             below = A.block(half, 0, rest, half),
             trailing = A.block(half, half, rest, rest);
  if(!cholesky<L>(corner))
    return false;
  // below := below corner^-T
  Array<Fixed_Float<L>> right = transposed<L>(below);
  solve_lower<L>(corner, right.view());
  for(size_t j = 0; j < half; ++j)
    for(size_t i = 0; i < rest; ++i)
      below(i, j) = right(j, i);
  // trailing := trailing - below below^T, its lower triangle
  const Residue_Matrix factor(Residues_Of::columns, digits_with_guard_word<L>,
                              Array_View<const Fixed_Float<L>>(right.view()));
  residue_product<L + 1>(
    factor, factor,
    [&](const size_t i, const size_t j, const Fixed_Float<L + 1> &sum) {
      Fixed_Float<L> &entry = trailing(j, i);
      entry = kernels::convert<L>(kernels::convert<L + 1>(entry) - sum);
    },
    Entries::upper_triangle);
  return cholesky<L>(trailing);
}

// result := T^-1 for a lower triangular T, with zeros above the diagonal
template <int L>
void invert_lower(const Array_View<const Fixed_Float<L>> &T,
                  const Array_View<Fixed_Float<L>> &result)
{
  for(size_t j = 0; j < result.width; ++j)
    for(size_t i = 0; i < result.height; ++i)
      result(i, j) = i == j ? one<L>() : Fixed_Float<L>();
  solve_lower<L>(T, result);
}

// (largest / smallest diagonal entry)^2 of a Cholesky factor: SDPB's estimate
// of the condition number
template <int L>
Fixed_Float<L> condition_number(const Array_View<const Fixed_Float<L>> &factor)
{
  if(factor.height == 0)
    return Fixed_Float<L>();
  Fixed_Float<L> largest = factor(0, 0), smallest = largest;
  for(size_t i = 1; i < factor.height; ++i)
    {
      if(largest < factor(i, i))
        largest = factor(i, i);
      if(factor(i, i) < smallest)
        smallest = factor(i, i);
    }
  const Fixed_Float<L> ratio = largest / smallest;
  return ratio * ratio;
}
}
