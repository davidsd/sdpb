#pragma once

#include <algorithm>
#include <cstdint>
#include <optional>

namespace Sdpb
{
// How accurate the Cholesky factor L of S and L^-1 B have to be, for a
// Q = (L^-1 B)^T (L^-1 B) that is factored in turn. Without a
// Factor_Accuracy, use all bits of the working precision.
//
// The two are not the same. An error of L changes Q only as a relative change
// of S would, by a factor of 1 + 2^-S_bits in every direction, however
// close to singular Q is. The rounding of a column of L^-1 B has no such
// structure: Q loses as many bits of it as its own factorization does.
struct Factor_Accuracy
{
  // Relative, of x^T S^-1 x for every x
  int64_t S_bits;
  // Rounding of each column of L^-1 B relative to its norm. The error
  // in L^-1 itself is common to all columns and belongs to S_bits.
  int64_t P_bits;

  // Keep at least two 24-bit digits in the Gram matrix (Q, or S in
  // SDPA mode). Even when a pivot costs few bits, truncating both
  // columns to about 32 bits left fewer than 24 in intermediate steps
  // of the one-dimensional tests.
  [[nodiscard]] int64_t Q_bits() const
  {
    return std::max<int64_t>(48, P_bits);
  }
};

// Precision to try on the same block in the next iteration. Products in a
// reduced-precision factorization may need fewer digits than fit in storage.
// Without product_digits, use the full width and a guard word.
struct Inverse_Precision
{
  int words;
  std::optional<int> product_digits;
};
}
