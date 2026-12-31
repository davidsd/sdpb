#include "sdpb/matrix/Q_Cholesky.hxx"

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"
#include "sdpb/matrix/Schur_Cholesky_Factor.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"
#include "sdpb/matrix/kernels/q/Message_Pump.hxx"
#include "sdpb/matrix/kernels/Residue_Basis.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/Direction_Accuracy.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <array>
#include <atomic>
#include <cmath>
#include <optional>
#include <random>
#include <thread>

namespace Sdpb
{
namespace
{
using Catch::Matchers::ContainsSubstring;

// Leading 449 columns of the 42nd block in the O(2) nmax 6 pattern.
// Two strips, gaps between columns, and a partial tile at the right.
// Use small integers below the first row so we can form P^T(P y) exactly.
constexpr int order = 449;
struct Column_Run
{
  int begin, end, first_row;
};
constexpr Column_Run runs[]
  = {{0, 42, 32}, {63, 163, 32}, {163, 184, 0}, {205, 280, 0}, {437, 449, 64}};

int solution(const int j)
{
  return j % 11 - 5;
}

// Only one process supplies the bad dimensions. All must throw before
// the first dependent reduction. Never solve with a previous factor.
void check_invalid_input(const mpi::Comm &comm)
{
  const int rank = mpi::Rank(comm);
  if(mpi::Size(comm) > 1)
    REQUIRE_THROWS_WITH(Q_Cholesky(1 + rank, comm),
                        ContainsSubstring("inconsistent order of Q"));
  Q_Cholesky Q(1, comm);
  std::vector<Staircase_Matrix> blocks;
  if(rank == 0)
    {
      Matrix P(1, 1);
      P.Set(0, 0, 2);
      blocks.emplace_back(P);
    }
  REQUIRE_THROWS_WITH(Q.cholesky(), ContainsSubstring("must be formed"));
  Q.syrk(blocks);
  REQUIRE_THROWS_WITH(Q.condition_number(),
                      ContainsSubstring("must be factored"));
  Q.cholesky();
  Matrix bad_height(rank == 0 ? 2 : 1, 1);
  REQUIRE_THROWS_WITH(Q.solve(bad_height),
                      ContainsSubstring("Incompatible right-hand sides"));
  if(mpi::Size(comm) > 1)
    {
      Matrix bad_width(1, rank == 0 ? 2 : 1);
      REQUIRE_THROWS_WITH(Q.solve(bad_width),
                          ContainsSubstring("Incompatible right-hand sides"));
    }
  Matrix rhs(1, 1);
  rhs.Set(0, 0, rank == 0 ? 8 : 0);
  rhs = Q.solve(rhs);
  REQUIRE(Abs(rhs.Get(0, 0) - 2) < limits::Epsilon<BigFloat>());
  if(rank == 0)
    blocks.emplace_back(Matrix(1, 2));
  REQUIRE_THROWS_WITH(Q.syrk(blocks),
                      ContainsSubstring("Incompatible block of P"));
  REQUIRE_THROWS_WITH(Q.cholesky(), ContainsSubstring("must be formed"));
  REQUIRE_THROWS_WITH(Q.solve(rhs), ContainsSubstring("must be factored"));
  REQUIRE_THROWS_WITH(Q.condition_number(),
                      ContainsSubstring("must be factored"));
}

// A single entry just above a grid point. Its square has a known value
// after truncation, even when the last base-2^24 digit is partial.
void check_product_bits(const mpi::Comm &comm)
{
  const int rank = mpi::Rank(comm);
  Q_Cholesky Q(1, comm);
  for(const int bits :
      {32, 47, 48, 49, 52, 63, 64, 65, 71, 72, 73, 95, 96, 97})
    {
      CAPTURE(bits);
      const BigFloat unit = power_of_2(-bits);
      const BigFloat truncated = BigFloat(0.75) + unit;
      std::vector<Staircase_Matrix> blocks;
      Matrix rhs(1, 1);
      Zero(rhs);
      if(rank == 0)
        {
          Matrix P(1, 1);
          P.Set(0, 0, -truncated - unit / 2);
          blocks.emplace_back(P);
          rhs.Set(0, 0, truncated * truncated);
        }
      Q.syrk(blocks, bits);
      REQUIRE(Q.num_bits() == bits);
      Q.cholesky();
      REQUIRE(Abs(Q.solve(rhs).Get(0, 0) - 1) < unit / 16);
    }
  REQUIRE(kernels::Residue_Basis(52, 0).num_primes == 5);
  REQUIRE_THROWS(kernels::Residue_Basis(0, 0));
}

// A Q given by its entries has the same solution as the same Q formed from P.
// Each process has a part of both.
void check_matrix(const mpi::Comm &comm)
{
  const int rank = mpi::Rank(comm), n = 137, m = 200;
  std::mt19937 rng(11 + rank);
  std::uniform_real_distribution<double> d(-1, 1);
  Matrix P(m, n), local_Q(n, n), rhs(n, 1);
  for(int i = 0; i < m; ++i)
    for(int j = 0; j < n; ++j)
      P.Set(i, j, d(rng));
  for(int j = 0; j < n; ++j)
    rhs.Set(j, 0, d(rng));
  Gemm(Orientation::TRANSPOSE, Orientation::NORMAL, 1, P, P, 0, local_Q);
  // Below the diagonal anything may stand, also the largest power of two of the
  // kernels' numbers. A sum of two of these over processes would fail.
  BigFloat largest(1);
  largest.gmp_float <<= (1ul << 29) - 2;
  for(int j = 0; j < n; ++j)
    for(int i = j + 1; i < n; ++i)
      local_Q.Set(i, j, largest);
  std::vector<Staircase_Matrix> blocks;
  blocks.emplace_back(P);
  Q_Cholesky from_P(n, comm), from_entries(n, comm);
  from_P.syrk(blocks);
  from_P.cholesky();
  int first = 0;
  from_entries.set_upper_by_columns(rank ? n : 65, [&](Matrix_View out) {
    REQUIRE(out.Height() - out.Width() == first);
    REQUIRE(out.Width() == std::min(64, n - first));
    Copy(LockedView(local_Q, 0, first, out.Height(), out.Width()), out);
    first += out.Width();
  });
  REQUIRE(first == n);
  from_entries.cholesky();

  // The condition number of Q is about 100
  BigFloat tolerance(limits::Epsilon<BigFloat>());
  tolerance.gmp_float <<= 20;
  const BigFloat a = from_P.condition_number(),
                 b = from_entries.condition_number();
  REQUIRE(Abs(a - b) < tolerance * a);
  const Matrix x = from_P.solve(rhs), y = from_entries.solve(rhs);
  for(int j = 0; j < n; ++j)
    REQUIRE(Abs(x.Get(j, 0) - y.Get(j, 0)) < tolerance);
}

void check_matrix_failures(const mpi::Comm &comm)
{
  const int n = 3;
  const auto make = [&](std::initializer_list<double> upper) {
    Matrix Q(3, 3);
    Zero(Q);
    if(mpi::Rank(comm) != 0)
      return Q;
    auto it = upper.begin();
    for(int i = 0; i < 3; ++i)
      for(int j = i; j < 3; ++j, ++it)
        {
          Q.Set(i, j, *it);
          Q.Set(j, i, *it);
        }
    return Q;
  };
  {
    INFO("zero on the diagonal");
    Q_Cholesky Q(n, comm);
    const auto bad = make({0, 1, 1, 2, 1, 2});
    REQUIRE_THROWS_AS(Q.set_upper(bad), Not_Positive_Definite);
  }
  {
    INFO("negative on the diagonal");
    Q_Cholesky Q(n, comm);
    const auto bad = make({-1, 0, 0, 2, 0, 2});
    REQUIRE_THROWS_AS(Q.set_upper(bad), Not_Positive_Definite);
  }
  {
    INFO("an off-diagonal entry too large for its row and column");
    Q_Cholesky Q(n, comm);
    const auto bad = make({1, 1000, 0, 2, 0, 2});
    REQUIRE_THROWS_AS(Q.set_upper(bad), Not_Positive_Definite);
  }
  {
    INFO("indefinite though every entry stays within its row and column");
    // [[1, 2, 0], [2, 1, 0], [0, 0, 1]]: eigenvalues -1, 1, 3.
    Q_Cholesky Q(n, comm);
    const auto bad = make({1, 2, 0, 1, 0, 1});
    Q.set_upper(bad);
    REQUIRE_THROWS_AS(Q.cholesky(), Not_Positive_Definite);
  }
  // The factor or the remainder has numbers above 1 in units of the diagonal,
  // which residues can't hold. On one strip of rows, on two and on two tiles.
  for(const int order : {16, 17, 65})
    {
      // The identity, but for corner at (0, 1) and equal entries in the last
      // column, from row first on
      const auto cholesky = [&](const int first, const int count,
                                const double entry, const double corner = 0) {
        Matrix bad(order, order);
        Zero(bad);
        if(mpi::Rank(comm) == 0)
          {
            ShiftDiagonal(bad, 1);
            bad.Set(0, 1, corner);
            for(int i = first; i < first + count; ++i)
              bad.Set(i, order - 1, entry);
          }
        Q_Cholesky Q(order, comm);
        Q.set_upper(std::move(bad));
        Q.cholesky();
      };
      INFO("order " << order);
      REQUIRE_THROWS_AS(cholesky(0, 1, 1.75), Not_Positive_Definite);
      REQUIRE_THROWS_AS(cholesky(0, 8, 1), Not_Positive_Definite);
      REQUIRE_THROWS_AS(cholesky(0, order - 1, 1.14), Not_Positive_Definite);
      REQUIRE_NOTHROW(cholesky(0, 1, 0.999));
      REQUIRE_NOTHROW(cholesky(0, 8, 0.35));
      // The first two rows are nearly the same. The second pivot is about
      // 2^-20, so the last column of the factor has 8.5 or 0.5 in that row.
      const double small = std::ldexp(1.0, -20),
                   corner = 1 - std::ldexp(1.0, -41);
      REQUIRE_THROWS_AS(cholesky(1, 1, 8.5 * small, corner),
                        Not_Positive_Definite);
      REQUIRE_NOTHROW(cholesky(1, 1, 0.5 * small, corner));
    }
}

void check_solve(const mpi::Comm &comm)
{
  const int rank = mpi::Rank(comm);
  std::vector<Staircase_Matrix> blocks;
  // The columns normalize to the same power of two after scaling.
  // Only restoring their original scales gives the correct estimate.
  if(rank == 0)
    {
      Matrix P(2, 2);
      Zero(P);
      P.Set(0, 0, BigFloat(1));
      P.Set(1, 1, BigFloat(2));
      blocks.emplace_back(P);
    }
  Q_Cholesky diagonal(2, comm);
  diagonal.syrk(blocks);
  diagonal.cholesky();
  REQUIRE(diagonal.condition_number() == BigFloat(4));

  blocks.clear();
  std::array<int, order> rhs{};
  // Add I once to give a known lower bound of one on every eigenvalue.
  if(rank == 0)
    {
      Matrix identity(order, order);
      Zero(identity);
      ShiftDiagonal(identity, BigFloat(1));
      blocks.emplace_back(identity);
      for(int j = 0; j < order; ++j)
        rhs.at(j) = solution(j);
    }
  if(rank == mpi::Size(comm) - 1)
    {
      Matrix P(96, order);
      Zero(P);
      for(int i = 0; i < P.Height(); ++i)
        {
          std::array<int, order> row{};
          int product = 0;
          for(const auto &run : runs)
            if(i >= run.first_row)
              for(int j = run.begin; j < run.end; ++j)
                {
                  const int entry = (i + 3 * j) % 7 + 1;
                  P.Set(i, j, BigFloat(entry));
                  row.at(j) = entry;
                  product += entry * solution(j);
                }
          // |rhs[j]| <= 5 + 96 * 449 * 49 * 5, well within an int.
          for(int j = 0; j < order; ++j)
            rhs.at(j) += row.at(j) * product;
        }
      blocks.emplace_back(P);
    }

  Q_Cholesky Q(order, comm);
  Q.syrk(blocks);
  Q.cholesky();
  // Reuse the factor. Include a second right hand side in each solve.
  for(const int sign : {1, -1})
    {
      Matrix dy(order, 2);
      for(int j = 0; j < order; ++j)
        for(int c = 0; c < 2; ++c)
          dy.Set(j, c, BigFloat(sign * (c + 1) * rhs.at(j)));
      // With exact integer right-hand sides, the sum of x^T Q x for
      // the two solutions x and 2x is five times x^T rhs.
      BigFloat local(0);
      for(int j = 0; j < order; ++j)
        local += BigFloat(rhs.at(j)) * solution(j);
      const BigFloat expected_squared = 5 * mpi::AllReduce(local, comm);
      const BigFloat squared = Q.solve_and_measure_squared_Q_norm(dy);
      BigFloat error = Abs(squared - expected_squared) / expected_squared;
      for(int j = 0; j < order; ++j)
        for(int c = 0; c < 2; ++c)
          {
            const BigFloat expected(sign * (c + 1) * solution(j));
            error = std::max(error, Abs(dy.Get(j, c) - expected));
          }
      // Leave half the bits for conditioning and rounding. Every rank
      // must take the same branch before the next collective.
      BigFloat tolerance(1);
      tolerance.gmp_float >>= gmp::Precision() / 2;
      int good = error < tolerance;
      MPI_Allreduce(MPI_IN_PLACE, &good, 1, MPI_INT, MPI_MIN, comm.comm);
      INFO("maximum error on this process " << error << ", tolerance "
                                            << tolerance);
      REQUIRE(good);
    }

  // A missing last column fails in the last diagonal tile. The other
  // processes have no blocks and still have to see the same refusal.
  blocks.clear();
  if(rank == 0)
    {
      Matrix P(order, order);
      Zero(P);
      ShiftDiagonal(P, BigFloat(1));
      P.Set(order - 1, order - 1, BigFloat(0));
      blocks.emplace_back(P);
    }
  Q.syrk(blocks);
  REQUIRE_THROWS_AS(Q.cholesky(), Not_Positive_Definite);
  REQUIRE_THROWS_WITH(Q.condition_number(),
                      ContainsSubstring("must be factored"));
}

// Cross terms within and between tiles, a short last range, zero
// columns and two blocks with very different column norms.
void check_pieces(const mpi::Comm &comm)
{
  constexpr int n = 67;
  const auto entry = [](const int b, const int i, const int j) {
    if(b == 0)
      return BigFloat(i == j ? 1 : 0);
    if(j % 7 == 0)
      return BigFloat(0);
    return BigFloat(((i + 1) * (j + 3)) % 17 - 8) / (b == 1 ? 3 : 4097);
  };
  const std::array<int, 3> rows{n, 9, 4};
  std::vector<int64_t> heights;
  std::vector<Staircase_Matrix> whole;
  const int rank = mpi::Rank(comm);
  const int ranks = mpi::Size(comm);
  const auto fill = [&](size_t b, int64_t first, Matrix_View out) {
    for(int j = 0; j < out.Width(); ++j)
      for(int i = 0; i < out.Height(); ++i)
        out.Set(i, j, entry(rank + ranks * b, i, first + j));
  };
  for(size_t b = rank; b < rows.size(); b += ranks)
    {
      Matrix block(rows.at(b), n);
      fill(heights.size(), 0, block);
      heights.push_back(rows.at(b));
      whole.emplace_back(block);
    }
  Q_Cholesky Q(n, comm);
  Q.syrk(whole);
  Q.cholesky();
  Matrix rhs(n, 1);
  for(int j = 0; j < n; ++j)
    rhs.Set(j, 0, rank == 0 ? solution(j) : 0);
  Matrix expected(rhs);
  expected = Q.solve(expected);
  // The first block is filled once, the others twice unless they are kept.
  const auto solve_in_pieces = [&](const Q_Cholesky::P_Memory_Limits &memory,
                                   const size_t expected_visits) {
    size_t visits = 0;
    Q.syrk_by_columns(heights, memory,
                      [&](size_t b, int64_t first, Matrix_View out) {
                        ++visits;
                        fill(b, first, out);
                      });
    Q.cholesky();
    REQUIRE(visits == expected_visits);
    return Q.solve(rhs);
  };
  const size_t twice = heights.empty() ? 0 : 2 * heights.size() - 1;
  const auto uncut = solve_in_pieces({n, 0}, twice);
  const auto kept = solve_in_pieces({n, size_t(1) << 30}, heights.size());
  // Room for the second block alone. It is there with one or two processes.
  const size_t bytes_of_second
    = heights.size() < 2 ? 0
                         : get_heap_allocated_bytes(Matrix(heights.at(1), n));
  const auto one_kept = solve_in_pieces(
    {n, bytes_of_second}, heights.size() < 2 ? heights.size() : twice - 1);
  Q.syrk_by_columns(heights, {29 + rank, size_t(1) << 30}, fill);
  Q.cholesky();
  rhs = Q.solve(rhs);
  // The identity bounds the inverse norm by one. Allow ten bits for
  // the sums and the scale of the other two blocks.
  const auto tolerance = 1024 * limits::Epsilon<BigFloat>();
  const auto bits = 2 * gmp::Precision();
  std::vector<BigFloat> product(n, BigFloat(0, bits));
  for(size_t b = 0; b < rows.size(); ++b)
    for(int i = 0; i < rows.at(b); ++i)
      {
        BigFloat dot(0, bits);
        for(int j = 0; j < n; ++j)
          dot += BigFloat(entry(b, i, j), bits) * rhs.Get(j, 0);
        for(int j = 0; j < n; ++j)
          product.at(j) += dot * entry(b, i, j);
      }
  for(int j = 0; j < n; ++j)
    {
      CAPTURE(j, product.at(j), rhs.Get(j, 0), expected.Get(j, 0));
      REQUIRE(Abs(uncut.Get(j, 0) - expected.Get(j, 0)) < tolerance);
      REQUIRE(kept.Get(j, 0) == uncut.Get(j, 0));
      REQUIRE(one_kept.Get(j, 0) == uncut.Get(j, 0));
      REQUIRE(Abs(rhs.Get(j, 0) - expected.Get(j, 0)) < tolerance);
      REQUIRE(Abs(product.at(j) - solution(j)) < tolerance);
    }
  // Throw on one process in the norm pass, then in the first range pair.
  for(const int fail_on : {1, 2})
    {
      int visits = 0;
      const auto throwing_fill
        = [&](size_t b, int64_t first, Matrix_View out) {
            if(rank == 0 && b == 0 && first == 29 && ++visits == fail_on)
              throw std::runtime_error("P generator failed");
            fill(b, first, out);
          };
      REQUIRE_THROWS_WITH(Q.syrk_by_columns(heights, {29, 0}, throwing_fill),
                          ContainsSubstring("P generator failed"));
      REQUIRE_THROWS_WITH(Q.solve(rhs), ContainsSubstring("must be factored"));
    }
  REQUIRE_THROWS_WITH(Q.syrk_by_columns(heights, {rank, 0}, fill),
                      ContainsSubstring("sizes of the blocks of P"));
  REQUIRE_THROWS_WITH(Q.solve(rhs), ContainsSubstring("must be factored"));
}

// A pivot a little above its error, rounded down so far that the next entry of
// the factor is above 1. The factorization must not go on with a part of it.
void check_rounded_pivot(const mpi::Comm &comm)
{
  const auto old_precision = gmp::Precision();
  gmp::SetPrecision(512);
  // R is rounded to multiples of 2^(-2 half). With 9 words the solver's numbers
  // end at the same bit, and the pivot is rounded down. With the 13 words of
  // the other tests, or if 9 words weren't compiled, it isn't, and the solution
  // is right.
  constexpr int half = 288;
  const bool rounded_down = Matrix(1, 1).num_words() == 9;
  // On one strip of rows, on two and on two tiles
  for(const int n : {16, 17, 65})
    {
      // The second pivot is coefficient^2 units before rounding. The last
      // column is e_n / 8 plus a combination of the others: (Q^-1)_nn = 64.
      const auto last_of_solution = [&](const double coefficient) {
        std::vector<Staircase_Matrix> blocks;
        Matrix rhs(n, 1);
        Zero(rhs);
        if(mpi::Rank(comm) == 0)
          {
            Matrix P(n + 1, n);
            Zero(P);
            ShiftDiagonal(P, 0.5);
            P.Set(0, 1, 0.75);
            P.Set(1, 1, std::ldexp(coefficient, -half));
            P.Set(n, 0, std::ldexp(1.0, -half - 2));
            P.Set(n, 1, std::ldexp(1.5, -half - 2));
            P.Set(1, n - 1, 63.0 / 64);
            P.Set(n - 1, n - 1, 0.125);
            blocks.emplace_back(P);
            rhs.Set(n - 1, 0, 1);
          }
        Q_Cholesky Q(n, comm);
        Q.syrk(blocks);
        Q.cholesky();
        return Q.solve(rhs).Get(n - 1, 0);
      };
      INFO("order " << n);
      if(rounded_down)
        REQUIRE_THROWS_AS(last_of_solution(69.0 / 16), Not_Positive_Definite);
      REQUIRE(Abs(last_of_solution(5) - 64) < 1e-10);
    }
  gmp::SetPrecision(old_precision);
}

// The negative base-two logarithms of the smallest eigenvalues of
// scaled P^T P below are rounded from 70-decimal-place eigensolves.
// Scale each column down by the next power of two above its norm.
void check_loss(const mpi::Comm &comm)
{
  const auto old_precision = gmp::Precision();
  gmp::SetPrecision(256);
  constexpr int n = 24;
  const auto check = [&](const Matrix &P, int expected) {
    Q_Cholesky Q(n, comm);
    std::vector<Staircase_Matrix> blocks;
    if(mpi::Rank(comm) == 0)
      blocks.emplace_back(P);
    Q.syrk(blocks);
    Q.cholesky();
    const auto loss = Q.lost_bits();
    CAPTURE(expected, loss);
    REQUIRE(loss >= expected - 8);
    REQUIRE(loss <= expected + 8);
    REQUIRE(loss == Q.lost_bits());
  };

  Matrix P(n, n);
  Zero(P);
  ShiftDiagonal(P, 1);
  P.Set(n - 2, n - 1, 1);
  P.Set(n - 1, n - 1, power_of_2(-20));
  check(P, 43);

  // A bidiagonal factor. With c = 1.5 the pivots lose just two
  // bits, while the smallest eigenvalue costs about 30.
  P.Set(n - 1, n - 1, 1);
  for(auto [c, expected] : {std::pair{1., 10}, {1.5, 31}, {2., 50}, {4., 95}})
    {
      for(int i = 1; i < n; ++i)
        P.Set(i - 1, i, -c);
      check(P, expected);
    }

  Matrix powers(2 * n, n);
  for(int i = 0; i < 2 * n; ++i)
    {
      const BigFloat x = BigFloat(i + 1) / (2 * n);
      BigFloat value(1);
      for(int j = 0; j < n; ++j)
        {
          powers.Set(i, j, value);
          value *= x;
        }
    }
  check(powers, 114);
  gmp::SetPrecision(old_precision);
}

// Q = (L^-1 B)^T (L^-1 B) for two columns of B that differ by 2^-90, so that Q
// is nearly zero in one direction. An S factored in few words must keep the
// leading bits of this direction too. The rounding of L^-1 B needs as many more
// bits as Q loses.
void check_nearly_singular(const mpi::Comm &comm)
{
  const auto old_precision = gmp::Precision();
  gmp::SetPrecision(256);
  // A Hilbert matrix, whose condition number is about 2^60, with rows and
  // columns of different sizes
  constexpr int n = 14;
  Matrix S(n, n), B(n, 2);
  for(int i = 0; i < n; ++i)
    {
      const BigFloat scale = power_of_2(7 * i % 40);
      for(int j = 0; j < n; ++j)
        S.Set(i, j, scale * power_of_2(7 * j % 40) / BigFloat(i + j + 1));
      B.Set(i, 0, scale * BigFloat(i + 1));
      B.Set(i, 1,
            B.Get(i, 0) + scale * power_of_2(-90) * BigFloat(i % 2 ? -1 : 1));
    }
  const Staircase_Matrix columns(B);
  // P (1, -1)^T, squared
  const auto small_direction = [&](const Staircase_Matrix &P) {
    Matrix x(2, 1), y(n, 1);
    x.Set(0, 0, BigFloat(1));
    x.Set(1, 0, BigFloat(-1));
    Gemv(Orientation::NORMAL, BigFloat(1), P, x, BigFloat(0), y);
    return Dotu(y, y);
  };
  // One process has the only block
  const auto local_blocks = [&](const Staircase_Matrix &P) {
    return std::vector<Staircase_Matrix>(mpi::Rank(comm) == 0 ? 1 : 0, P);
  };

  const Staircase_Matrix P_all_bits
    = Schur_Cholesky_Factor(S, columns.row_order())
        .lower_triangular_solve(columns);
  Q_Cholesky Q(2, comm);
  Q.syrk(local_blocks(P_all_bits));
  Q.cholesky();
  const int64_t lost_bits = Q.lost_bits();
  CAPTURE(lost_bits);
  REQUIRE(lost_bits > 90);
  REQUIRE(lost_bits < 200);

  const Factor_Accuracy accuracy{32, lost_bits + 32};
  const Schur_Cholesky_Factor factor(S, columns.row_order(), std::nullopt,
                                     accuracy);
  REQUIRE(factor.inverse_precision().has_value());
  REQUIRE(factor.inverse_precision()->words == 3);
  const Staircase_Matrix P = factor.lower_triangular_solve(columns);
  const BigFloat expected = small_direction(P_all_bits),
                 error = Abs(small_direction(P) - expected);
  REQUIRE(error > BigFloat(0));
  REQUIRE(error < power_of_2(-28) * expected);

  Q.syrk(local_blocks(P), accuracy.P_bits);
  Q.cholesky();
  REQUIRE(Q.num_bits() == accuracy.P_bits);
  // Compare like probes: the second factorization of Q uses a new draw.
  Q_Cholesky repeat(2, comm);
  repeat.syrk(local_blocks(P), accuracy.P_bits);
  repeat.cholesky();
  REQUIRE(repeat.lost_bits() == lost_bits);
  Direction_Accuracy direction;
  REQUIRE(!direction.for_next_step());
  direction.record_lost_bits(repeat);
  REQUIRE(direction.estimated_bits(Factor_Accuracy{32, lost_bits + 23}) == 23);
  REQUIRE(direction.estimated_bits(accuracy) == 32);
  REQUIRE(direction.has_enough_bits(lost_bits + 24));
  REQUIRE_FALSE(direction.has_enough_bits(lost_bits + 23));
  direction.record_cancellation(power_of_2(20), BigFloat(1));
  REQUIRE(direction.estimated_bits(Factor_Accuracy{32, lost_bits + 48}) < 24);
  const auto next = direction.for_next_step().value();
  REQUIRE(next.S_bits >= 42);
  REQUIRE(next.P_bits == lost_bits + next.S_bits);
  direction.record_lost_bits(repeat);
  REQUIRE(direction.for_next_step()->S_bits == 32);

  // A Q that isn't made from few bits has all of them, also after one that is
  {
    Matrix local_Q(2, 2);
    Zero(local_Q);
    if(mpi::Rank(comm) == 0)
      ShiftDiagonal(local_Q, 1);
    Q.set_upper(local_Q);
    REQUIRE(Q.num_bits() >= 256);
    Q.syrk(local_blocks(P), accuracy.P_bits);
    const std::vector<int64_t> no_blocks;
    Q.syrk_by_columns(no_blocks, {2, 0}, [](size_t, int64_t, Matrix_View) {});
    REQUIRE(Q.num_bits() >= 256);
  }
  if(mpi::Size(comm) > 1)
    REQUIRE_THROWS_WITH(
      Q.syrk(local_blocks(P), mpi::Rank(comm) == 0 ? 64 : 65),
      ContainsSubstring("the same number of bits"));

  // With too few bits, a pivot isn't positive or the lost bits show it
  Q.syrk(local_blocks(P), lost_bits - 40);
  bool is_accurate = false;
  try
    {
      Q.cholesky();
      is_accurate = Q.num_bits() - Q.lost_bits() >= 24;
    }
  catch(const Not_Positive_Definite &)
    {}
  REQUIRE(!is_accurate);
  gmp::SetPrecision(old_precision);
}
}

TEST_CASE("Q_Cholesky")
{
  const kernels::Threads threads(1);
  check_invalid_input(mpi::COMM_SELF);
  check_product_bits(mpi::COMM_SELF);
  check_solve(mpi::COMM_SELF);
  check_pieces(mpi::COMM_SELF);
  check_rounded_pivot(mpi::COMM_SELF);
  check_matrix(mpi::COMM_SELF);
  check_matrix_failures(mpi::COMM_SELF);
}

// Run separately with at least two processes, each with two available CPUs.
TEST_CASE("Q_Cholesky distributed", "[.mpi]")
{
  REQUIRE(mpi::Size() >= 2);
  const kernels::Threads threads(2);
  check_invalid_input(mpi::COMM_WORLD);
  check_product_bits(mpi::COMM_WORLD);
  check_solve(mpi::COMM_WORLD);
  check_pieces(mpi::COMM_WORLD);
  check_rounded_pivot(mpi::COMM_WORLD);
  check_matrix(mpi::COMM_WORLD);
  check_matrix_failures(mpi::COMM_WORLD);
  // One underprovisioned rank must prevent all ranks entering the queues.
  const kernels::Threads limited(mpi::Rank() == 0 ? 1 : 2);
  REQUIRE_THROWS_WITH(Q_Cholesky(2, mpi::COMM_WORLD),
                      ContainsSubstring("at least two threads per process"));
}

TEST_CASE("Few digits of a nearly singular Q")
{
  const kernels::Threads threads(1);
  check_loss(mpi::COMM_SELF);
  check_nearly_singular(mpi::COMM_SELF);
}

// Run separately with at least two processes, each with two available CPUs.
TEST_CASE("Few digits of a nearly singular distributed Q", "[.mpi]")
{
  REQUIRE(mpi::Size() >= 2);
  const kernels::Threads threads(2);
  check_loss(mpi::COMM_WORLD);
  check_nearly_singular(mpi::COMM_WORLD);
}

// Run with two processes under a timeout. Expect MPI_Abort and the
// diagnostic below. No send matches the outstanding receive.
TEST_CASE("Q worker failure", "[.mpi]")
{
  REQUIRE(mpi::Size() == 2);
  const kernels::Threads threads(2);
  const int rank = mpi::Rank();
  kernels::Message_Pump pump(MPI_COMM_WORLD);
  uint64_t buffer = 0;
  pump.receive(1 - rank, 0, &buffer, sizeof(buffer), {});
  // The self-message completes only after the pump has posted both
  // receives. Its callback hands the failure over to the computing thread.
  std::atomic<bool> posted{false};
  uint64_t confirmation = 0;
  const uint64_t ready = 1;
  pump.receive(rank, 1, &confirmation, sizeof(confirmation),
               [&] { posted = true; });
  pump.send(rank, 1, &ready, sizeof(ready), {});
  pump.run_with_workers([] { return false; },
                        [&](const auto &done) {
                          while(!done())
                            {
                              if(rank == 0 && posted)
                                throw std::runtime_error(
                                  "deliberate failure in Q");
                              std::this_thread::yield();
                            }
                        });
  FAIL("the failed worker did not end both processes");
}
}
