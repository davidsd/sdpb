// Numbers of absolute value at most 1 as integers x 2^num_bits, and
// those integers modulo the primes of a Residue_Basis.
//
// Q's columns are scaled once so that the norm of every column of P is at most
// 1. By the Cauchy-Schwarz inequality every partial sum of Q = P^T P, every
// remainder Q - R^T R during its Cholesky factorization and every entry of the
// factor R is then at most 1. One basis with room for a sum of size 1
// therefore serves the whole computation, however many terms are added, and a
// remainder can stay in residues until its turn to be factored. The last two
// need not hold if Q isn't positive definite, or is so nearly singular that
// rounding matters. Tile_Cholesky::factor() finds that out.
#pragma once

#include "sdpb/matrix/kernels/gemm.hxx"
#include "sdpb/matrix/kernels/Array.hxx"
#include "sdpb/matrix/kernels/Residue_Basis.hxx"
#include "sdpb/matrix/kernels/residue_product.hxx"
#include "sdpb/matrix/kernels/Scratch.hxx"

#include <algorithm>

namespace Sdpb::kernels
{
// The residues of a tile: for each prime a column-major matrix of the tile's
// size. A reduced residue is about 2^22 at most and exact in a float.
using Residue_Tile = Array<float>;

// residues(e, p) = x(e) 2^(-exponent) as an integer modulo prime first_prime +
// p, for num_primes primes. Requires |x(e)| 2^(-exponent) <= 1.
template <int L>
void to_residues(const Residue_Basis &basis, const int first_prime,
                 const int num_primes, const Fixed_Float<L> *x,
                 const size_t count, const int exponent, double *residues,
                 const size_t ld_residues)
{
  constexpr size_t batch = 1024;
  Scratch scratch;
  double *digits = scratch.get<double>(batch * basis.num_digits);
  for(size_t first = 0; first < count; first += batch)
    {
      const size_t n = std::min(batch, count - first);
      for(size_t e = 0; e < n; ++e)
        write_digits(x[first + e], exponent, basis, digits + e, n);
      digits_to_residues(basis, first_prime, num_primes, n, digits, n,
                         residues + first, ld_residues);
    }
}

// The same, stored as float
template <int L>
void to_residues(const Residue_Basis &basis, const int first_prime,
                 const int num_primes, const Fixed_Float<L> *x,
                 const size_t count, const int exponent, float *residues,
                 const size_t ld_residues)
{
  constexpr size_t batch = 1024;
  Scratch scratch;
  double *computed = scratch.get<double>(batch * num_primes);
  for(size_t first = 0; first < count; first += batch)
    {
      const size_t n = std::min(batch, count - first);
      to_residues(basis, first_prime, num_primes, x + first, n, exponent,
                  computed, n);
      for(int p = 0; p < num_primes; ++p)
        std::copy_n(computed + n * p, n, residues + first + ld_residues * p);
    }
}

inline void reduce(const Residue_Basis &basis, const int prime,
                   const size_t count, float *x)
{
  constexpr size_t batch = 1024;
  double y[batch];
  for(size_t first = 0; first < count; first += batch)
    {
      const size_t n = std::min(batch, count - first);
      std::copy_n(x + first, n, y);
      reduce(basis, prime, n, y);
      std::copy_n(y, n, x + first);
    }
}

// x(e) = the number with residues sums(e, p), a sum of products of two integers
template <int L>
void from_residues(const Residue_Basis &basis, const double *sums,
                   const size_t ld_sums, const size_t count, Fixed_Float<L> *x)
{
  constexpr size_t batch = 1024;
  const int H = basis.num_result_digits, P = basis.num_primes;
  const int64_t unit = basis.log2_unit_of_result();
  Scratch scratch;
  double *scaled = scratch.get<double>(batch * P),
         *quotients = scratch.get<double>(batch),
         *digits = scratch.get<double>(batch * H);
  for(size_t first = 0; first < count; first += batch)
    {
      const size_t n = std::min(batch, count - first);
      for(int p = 0; p < P; ++p)
        {
          double *to = scaled + p * n;
          std::copy_n(sums + first + p * ld_sums, n, to);
          reduce_with_cofactor(basis, p, n, to);
        }
      std::fill_n(quotients, n, 0.0);
      std::fill_n(digits, n * H, 0.0);
      add_result_digits(basis, 0, P, n, scaled, n, quotients, digits, n);
      finish_result_digits(basis, n, quotients, digits, n);
      read_digits<L>(H, n, digits, n, unit, x + first);
    }
}
}
