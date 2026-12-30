// All eigenvalues and eigenvectors of a symmetric matrix of doubles. Our own
// for the reason given in smallest_eigenvalue.hxx.
#pragma once

#include "Threads.hxx"

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <vector>

namespace Sdpb::kernels
{
// A = V diagonal(eigenvalues) V^T
struct Symmetric_Eigenvectors
{
  std::vector<double> eigenvalues;
  std::vector<double> V; // n x n, column-major
};

// Several sums side by side, so that the compiler can use vector instructions
inline double dot(const size_t n, const double *x, const double *y)
{
  constexpr size_t lanes = 8;
  std::array<double, lanes> sums{};
  size_t i = 0;
  for(; i + lanes <= n; i += lanes)
    for(size_t lane = 0; lane < lanes; ++lane)
      sums[lane] += x[i + lane] * y[i + lane];
  double result = 0;
  for(; i < n; ++i)
    result += x[i] * y[i];
  for(const double sum : sums)
    result += sum;
  return result;
}

// Jacobi's method on the columns of W = A + shift. The shift makes W positive.
// Rotations of two columns at a time make all columns orthogonal. Then each is
// an eigenvector times its eigenvalue of A + shift: W W^T doesn't change, and
// equals (A + shift)^2.
//
// A: all of it stored, column-major, with a norm below 1e70, so that no product
// here overflows. The eigenvalues have errors of about 1e-10 times 1 + the norm
// of A.
// The result doesn't depend on the number of threads, the C library or the
// compiler, if this is compiled with -ffp-contract=off (see CMakeLists.txt).
inline Symmetric_Eigenvectors
symmetric_eigenvectors(const size_t n, std::vector<double> A)
{
  constexpr double max_cosine = 1e-10;
  // The cosines shrink quadratically at the end, so in practice less than ten
  // sweeps over all pairs are needed
  constexpr int max_sweeps = 30;
  // Pairs for one task. Small matrices stay on one thread
  const size_t pairs_per_task = 1 + 10000 / (n + 1);

  std::vector<double> &W = A;
  // The 1 is for matrices that are zero, or almost
  const double shift = 1 + 2 * std::sqrt(dot(n * n, A.data(), A.data()));
  for(size_t i = 0; i < n; ++i)
    W[i + n * i] += shift;
  // False if columns p and q are orthogonal already
  const auto rotate = [&](const size_t p, const size_t q) {
    double *const W_p = W.data() + n * p, *const W_q = W.data() + n * q;
    const double pp = dot(n, W_p, W_p), qq = dot(n, W_q, W_q),
                 pq = dot(n, W_p, W_q);
    if(!(std::fabs(pq) > max_cosine * std::sqrt(pp * qq)))
      return false;
    // The smaller of the two angles that make the columns orthogonal. Not with
    // std::hypot, whose last digit depends on the C library. The shift keeps the
    // norms of all columns within a factor of 3, so no square is too large
    const double cotangent
      = (qq - pp) / (2 * pq),
      tangent
      = std::copysign(1.0, cotangent)
        / (std::fabs(cotangent) + std::sqrt(1 + cotangent * cotangent)),
      cosine = 1 / std::sqrt(1 + tangent * tangent), sine = tangent * cosine;
    for(size_t k = 0; k < n; ++k)
      {
        const double x = W_p[k], y = W_q[k];
        W_p[k] = cosine * x - sine * y;
        W_q[k] = sine * x + cosine * y;
      }
    return true;
  };

  // A sweep as a tournament: in each round every column meets another one, and
  // after the last round it has met them all. With an odd number of columns
  // one of them has a rest in each round.
  const size_t players = n + n % 2;
  std::atomic<bool> is_changed = n > 1;
  for(int sweep = 0; sweep < max_sweeps && is_changed; ++sweep)
    {
      is_changed = false;
      for(size_t round = 0; round + 1 < players; ++round)
        parallel_for_chunks(players / 2, pairs_per_task,
                            [&](const size_t first, const size_t count) {
                              for(size_t i = first; i < first + count; ++i)
                                {
                                  const size_t others
                                    = players - 1,
                                    p = (round + i) % others,
                                    q = i == 0 ? others
                                               : (round + others - i) % others;
                                  if(p < n && q < n && rotate(p, q))
                                    is_changed = true;
                                }
                            });
    }

  Symmetric_Eigenvectors result;
  for(size_t j = 0; j < n; ++j)
    {
      double *const W_j = W.data() + n * j;
      const double norm = std::sqrt(dot(n, W_j, W_j));
      result.eigenvalues.push_back(norm - shift);
      for(size_t i = 0; i < n; ++i)
        W_j[i] /= norm;
    }
  result.V = std::move(W);
  return result;
}
}
