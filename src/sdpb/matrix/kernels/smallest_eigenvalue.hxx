// The smallest eigenvalue of a symmetric matrix of doubles. Our own, since a
// LAPACK calls a BLAS, and none copes with many threads that call it at once
// (gemm.hxx).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace Sdpb::kernels
{
// Householder's reduction of the n x n matrix A (all of it stored,
// column-major, overwritten) to a tridiagonal one with the same eigenvalues
inline void
tridiagonalize(const size_t n, double *A, std::vector<double> &diagonal,
               std::vector<double> &off_diagonal)
{
  diagonal.assign(n, 0);
  off_diagonal.assign(n, 0); // off_diagonal[k] couples k and k + 1
  std::vector<double> w(n);
  for(size_t k = 0; k < n; ++k)
    {
      double *v = A + k * n;
      diagonal[k] = v[k];
      if(k + 1 == n)
        break;
      // Only the direction of v counts. With its largest entry of order one,
      // no square that matters is too small or too large for a double
      double largest_below = 0;
      for(size_t i = k + 2; i < n; ++i)
        largest_below = std::max(largest_below, std::fabs(v[i]));
      if(largest_below == 0)
        {
          off_diagonal[k] = v[k + 1];
          continue;
        }
      const int exponent
        = std::ilogb(std::max(largest_below, std::fabs(v[k + 1])));
      for(size_t i = k + 1; i < n; ++i)
        v[i] = std::ldexp(v[i], -exponent);
      double below = 0;
      for(size_t i = k + 2; i < n; ++i)
        below += v[i] * v[i];
      // H = 1 - beta v v^T sends the column to (alpha, 0, ...)
      const double norm = std::sqrt(v[k + 1] * v[k + 1] + below),
                   alpha = v[k + 1] > 0 ? -norm : norm;
      v[k + 1] -= alpha;
      const double beta = 2 / (v[k + 1] * v[k + 1] + below);
      off_diagonal[k] = std::ldexp(alpha, exponent);

      // The rest becomes H A H = A - v w^T - w v^T
      std::fill(w.begin() + k + 1, w.end(), 0.0);
      for(size_t j = k + 1; j < n; ++j)
        {
          const double *column = A + j * n;
          const double v_j = v[j];
          for(size_t i = k + 1; i < n; ++i)
            w[i] += column[i] * v_j;
        }
      double v_w = 0;
      for(size_t i = k + 1; i < n; ++i)
        {
          w[i] *= beta;
          v_w += v[i] * w[i];
        }
      for(size_t i = k + 1; i < n; ++i)
        w[i] -= 0.5 * beta * v_w * v[i];
      for(size_t j = k + 1; j < n; ++j)
        {
          double *column = A + j * n;
          const double v_j = v[j], w_j = w[j];
          for(size_t i = k + 1; i < n; ++i)
            column[i] -= v[i] * w_j + w[i] * v_j;
        }
    }
}

// A (all of it stored) is overwritten
inline double smallest_eigenvalue(const size_t n, double *A)
{
  std::vector<double> diagonal, off_diagonal;
  tridiagonalize(n, A, diagonal, off_diagonal);
  // Gershgorin's bounds, then bisection: all eigenvalues are above t if and
  // only if every pivot of the elimination of T - t is positive
  double low = std::numeric_limits<double>::infinity(), high = low;
  for(size_t i = 0; i < n; ++i)
    {
      const double radius = std::fabs(off_diagonal[i])
                            + (i > 0 ? std::fabs(off_diagonal[i - 1]) : 0);
      low = std::min(low, diagonal[i] - radius);
      high = std::min(high, diagonal[i]);
    }
  const auto all_above = [&](const double t) {
    double pivot = diagonal[0] - t;
    for(size_t i = 1; i < n && pivot > 0; ++i)
      pivot
        = diagonal[i] - t - off_diagonal[i - 1] * off_diagonal[i - 1] / pivot;
    return pivot > 0;
  };
  for(;;)
    {
      const double middle = low + 0.5 * (high - low);
      if(!(low < middle && middle < high))
        return low;
      (all_above(middle) ? low : high) = middle;
    }
}
}
