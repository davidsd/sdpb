#pragma once

#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

namespace Sdpb
{
// C = A B, by integer arithmetic modulo
// many primes, so that the O(n^3) work is cblas_dgemm's.
//
// Row i of A and column j of B are scaled by powers of 2 so that their
// largest entries are about 2^bits, bits = gmp::Precision() + guard_bits,
// and rounded to integers. The product of the integers is exact up to an
// error far below that rounding, so the error of (A B)_ij is at most about
//
//   k 2^-bits max_l |A_il| max_l |B_lj|
//
// (k = A.Width()): a bound by the largest entries of the row and the column,
// where a sum of BigFloat products has one by the terms of the sum.
//
// An entry of C depends on its row of A, its column of B, k and bits only:
// the same product over other rows and columns at once gives the same bits.
// Threads may call this together.
void multimodular_product(Simple_Matrix<BigFloat> &C,
                          const Simple_Matrix<BigFloat> &A,
                          const Simple_Matrix<BigFloat> &B, long guard_bits);

// Whether multimodular_product() can work at gmp::Precision() + guard_bits,
// for any A.Width() up to 2^24 (up to 3264 bits)
bool multimodular_product_is_supported(long guard_bits);
}
