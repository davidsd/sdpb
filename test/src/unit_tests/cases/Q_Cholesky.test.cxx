#include "sdpb/matrix/Q_Cholesky.hxx"

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"
#include "sdpb/matrix/kernels/q/Message_Pump.hxx"
#include "test_util/Scoped_Precision.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <array>
#include <atomic>
#include <cmath>
#include <thread>

using Catch::Matchers::ContainsSubstring;

namespace Sdpb
{
namespace
{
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
      dy = Q.solve(dy);
      BigFloat error(0);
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

// A pivot a little above its error, rounded down so far that the next entry of
// the factor is above 1. The factorization must not go on with a part of it.
void check_rounded_pivot(const mpi::Comm &comm)
{
  const Test_Util::Scoped_Precision restore_precision;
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
}
}

TEST_CASE("Q_Cholesky")
{
  const kernels::Threads threads(1);
  check_invalid_input(mpi::COMM_SELF);
  check_solve(mpi::COMM_SELF);
  check_rounded_pivot(mpi::COMM_SELF);
}

TEST_CASE("Q_Cholesky distributed")
{
  if(mpi::Size() == 1)
    SKIP("Needs several processes");
  const int num_threads = GENERATE(1, 2);
  CAPTURE(num_threads);
  const kernels::Threads threads(num_threads);
  check_invalid_input(mpi::COMM_WORLD);
  check_solve(mpi::COMM_WORLD);
  check_rounded_pivot(mpi::COMM_WORLD);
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
