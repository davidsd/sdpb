#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/parallel_for.hxx"

#include "sdpb/sdp_solve/read_text_block.hxx"
#include "sdpb/sdp_solve/write_text_block.hxx"
#include <unistd.h>
#include <catch2/catch_amalgamated.hpp>
#include <chrono>
#include <mutex>
#include <random>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <vector>

namespace Sdpb
{
static_assert(!std::is_convertible_v<Const_Matrix_View, Matrix_View>);
static_assert(!std::is_constructible_v<Matrix, Matrix_View>);
static_assert(!std::is_constructible_v<Const_Matrix_View, Matrix &&>);

TEST_CASE("Binary state preserves all matrix words", "[matrix]")
{
  Matrix source(1, 1), resumed(1, 1);
  const mp_bitcnt_t bits = 64 * (source.num_words() - 1);
  BigFloat saved(0, bits), loaded(0, bits);
  std::vector<byte> bytes(saved.SerializedSize());
  for(int shift = -128; shift <= 128; ++shift)
    {
      CAPTURE(shift);
      // Every bit of the mantissa is significant, even when the build
      // uses wider kernels than the requested process precision.
      BigFloat x(1, bits + 192);
      x.gmp_float <<= bits + 64;
      x.gmp_float -= 1;
      x.gmp_float >>= bits + 64 - shift;
      if(shift % 2)
        x.gmp_float = -x.gmp_float;
      source.Set(0, 0, x);
      source.Get(0, 0, saved);
      saved.Serialize(bytes.data());
      loaded.Deserialize(bytes.data());
      resumed.Set(0, 0, loaded);
      resumed.Get(0, 0, saved);
      REQUIRE(saved == x);
    }
}

TEST_CASE("Text state preserves all matrix words", "[matrix]")
{
  Matrix source(257, 1), resumed(257, 1);
  const mp_bitcnt_t bits = GMP_NUMB_BITS * source.num_words();
  // Every bit set, every possible alignment relative to a GMP limb.
  for(int shift = -128; shift <= 128; ++shift)
    {
      BigFloat x(shift % 2 ? -1 : 1, bits + 128);
      x.gmp_float <<= bits;
      x.gmp_float += shift % 2 ? 1 : -1;
      x.gmp_float >>= bits - shift;
      source.Set(shift + 128, 0, x);
    }
  const auto path = std::filesystem::temp_directory_path()
                    / ("Matrix.test." + std::to_string(::getpid()));
  write_text_block(source, path);
  read_text_block(resumed, path);
  std::ofstream(path, std::ios::app) << "1\n";
  REQUIRE_THROWS(read_text_block(resumed, path));
  std::filesystem::remove(path);
  BigFloat expected(0, bits + 128), actual(0, bits + 128);
  for(int i = 0; i < source.Height(); ++i)
    {
      CAPTURE(i);
      source.Get(i, 0, expected);
      resumed.Get(i, 0, actual);
      REQUIRE(actual == expected);
    }
}

TEST_CASE("A small nonzero dot product survives zero terms", "[matrix]")
{
  Matrix a(2, 1), b(2, 1);
  BigFloat x(1), large(1);
  x.gmp_float >>= 134217730;
  large.gmp_float <<= 268435456;
  a.Set(0, 0, x);
  b.Set(0, 0, x);
  a.Set(1, 0, large);
  b.Set(1, 0, 0);
  REQUIRE(Dotu(a, b) == x * x);
  REQUIRE_THROWS_AS(Dotu(a, a), std::overflow_error);
}

TEST_CASE("Sparse symmetric product", "[matrix]")
{
  constexpr int n = 6, k = 9;
  Matrix B(n, k), C(n, k), dense(n, n), expected(n, k);
  Zero(dense);
  for(int i = 0; i < n; ++i)
    for(int j = 0; j < k; ++j)
      {
        // Rows of very different scales, and some zeros.
        BigFloat x(BigFloat((i * 7 + j * 5) % 11 - 5) / 3);
        x.gmp_float <<= 40 * i;
        B.Set(i, j, x);
      }
  const std::vector<Sparse_Entry> A{
    {0, 0, 2}, {0, 5, -3}, {1, 4, 7}, {4, 4, BigFloat(1) / 7}, {4, 5, 1}};
  for(const auto &[i, j, value] : A)
    {
      dense.Set(i, j, value);
      dense.Set(j, i, value);
    }
  // Rows 2 and 3 of A are zero, and C is overwritten.
  for(int i = 0; i < n; ++i)
    for(int j = 0; j < k; ++j)
      C.Set(i, j, 17);
  SparseSymm(A, B, C);
  for(int i = 0; i < n; ++i)
    for(int j = 0; j < k; ++j)
      {
        BigFloat sum(0), largest(0);
        for(int l = 0; l < n; ++l)
          {
            const BigFloat term = dense.Get(i, l) * B.Get(l, j);
            sum += term;
            largest = Max(largest, Abs(term));
          }
        CAPTURE(i, j, sum, C.Get(i, j));
        REQUIRE(Abs(C.Get(i, j) - sum)
                <= 16 * limits::Epsilon<BigFloat>() * largest);
      }
  REQUIRE_THROWS(SparseSymm({{1, 0, 1}}, B, C));
  REQUIRE_THROWS(SparseSymm({{0, n, 1}}, B, C));
  REQUIRE_THROWS(SparseSymm(A, B, B));
}

TEST_CASE("A product sees writes through existing submatrices", "[matrix]")
{
  const BigFloat zero(0), one(1), seven(7);
  Matrix identity(4, 4);
  Zero(identity);
  ShiftDiagonal(identity, one);
  Matrix original(identity);
  auto part = View(original, 1, 1, 1, 1);
  const auto read_only = LockedView(original, 0, 0, 4, 4);
  original.keep_residues(Residues_Of::columns);
  original.keep_residues(Residues_Of::rows);
  Matrix A(std::move(original));
  Matrix product(4, 4);
  Gemm(Orientation::NORMAL, Orientation::NORMAL, one, identity, read_only,
       zero, product);
  REQUIRE(Abs(product.Get(1, 1) - one) < limits::Epsilon<BigFloat>());
  REQUIRE(get_heap_allocated_bytes(A) > get_heap_allocated_bytes(identity));

  part.Set(0, 0, seven);
  REQUIRE(A.Get(1, 1) == seven);
  REQUIRE(A.Get(1, 1).Precision() == gmp::Precision());
  REQUIRE(get_heap_allocated_bytes(A) == get_heap_allocated_bytes(identity));
  Gemm(Orientation::NORMAL, Orientation::NORMAL, one, identity, read_only,
       zero, product);
  // Reconstruction followed by truncation can lose the last stored bit,
  // including for an integer. Compare at working precision and also
  // require bitwise agreement with the independent direct-write control.
  const BigFloat tolerance = limits::Epsilon<BigFloat>();
  REQUIRE(Abs(product.Get(1, 1) - seven) < tolerance);
  Matrix control(identity), fresh(4, 4);
  control.Set(1, 1, seven);
  Gemm(Orientation::NORMAL, Orientation::NORMAL, one, identity, control, zero,
       fresh);
  REQUIRE(product.Get(1, 1) == fresh.Get(1, 1));

  A.keep_residues(Residues_Of::rows);
  const auto whole = View(A, 0, 0, 4, 4);
  parallel_for(4, [&](size_t i) { View(whole, i, i, 1, 1).Set(0, 0, seven); });
  Matrix copy(A);
  Gemm(Orientation::NORMAL, Orientation::NORMAL, one, A, identity, zero,
       product);
  Gemm(Orientation::NORMAL, Orientation::NORMAL, one, copy, identity, zero,
       fresh);
  for(int i = 0; i < 4; ++i)
    {
      CAPTURE(i);
      REQUIRE(product.Get(i, i) == fresh.Get(i, i));
      REQUIRE(Abs(product.Get(i, i) - seven) < tolerance);
    }
}

TEST_CASE("Products with a vector are accurate for any length", "[matrix]")
{
  const auto old_precision = gmp::Precision();
  gmp_randclass random(gmp_randinit_default);
  random.seed(1);
  // From one set of kernels to the next, 5 to 17 words
  for(const int bits : {256, 384, 512, 768, 1024})
    {
      gmp::SetPrecision(bits);
      const int words = Matrix(1, 1).num_words();
      // Get() returns as many bits as numbers have by default
      gmp::SetPrecision(64 * (words - 1));
      // Exact for the products and sums below
      constexpr int exact = 6000;
      const auto entry = [&](const int shift) {
        BigFloat x(0, mp_bitcnt_t(64 * words));
        x.gmp_float = random.get_f(64 * words) - 0.5;
        if(shift >= 0)
          x.gmp_float <<= shift;
        else
          x.gmp_float >>= -shift;
        return x;
      };
      // The kernels add their terms in pieces
      for(const int n : {1, 31, 32, 33, 64, 524, 3500})
        // How far the sizes of a_k and x_k run in opposite directions
        for(const int spread : {0, 300})
          {
            const int rows = 5;
            Matrix A(rows, n), A_transposed(n, rows), x(n, 1), y(rows, 1),
              y_transposed(rows, 1);
            std::vector<mpf_class> sums(rows, mpf_class(0, exact)),
              largest(rows, mpf_class(0, exact));
            for(int k = 0; k < n; ++k)
              {
                const int shift = spread ? (k * 37) % spread : 0;
                x.Set(k, 0, entry(-shift));
                for(int i = 0; i < rows; ++i)
                  {
                    // Later rows have terms of many sizes
                    A.Set(i, k, entry(shift - (i > 2 ? (k * 13) % 200 : 0)));
                    A_transposed.Set(k, i, A.Get(i, k));
                    mpf_class term(A.Get(i, k).gmp_float, exact);
                    term *= mpf_class(x.Get(k, 0).gmp_float, exact);
                    sums[i] += term;
                    largest[i] = std::max(largest[i], mpf_class(abs(term)));
                  }
              }
            Gemv(Orientation::NORMAL, BigFloat(1), A, x, BigFloat(0), y);
            Gemv(Orientation::TRANSPOSE, BigFloat(1), A_transposed, x,
                 BigFloat(0), y_transposed);
            for(int i = 0; i < rows; ++i)
              {
                CAPTURE(bits, words, n, spread, i);
                mpf_class rounding(abs(sums[i]), exact),
                  guarded(largest[i] * n, exact);
                rounding >>= 64 * (words - 1) - 2;
                guarded >>= 64 * words - 6;
                const mpf_class allowed(rounding + guarded, exact);
                for(const Matrix *result : {&y, &y_transposed})
                  {
                    mpf_class error(result->Get(i, 0).gmp_float, exact);
                    error -= sums[i];
                    REQUIRE(abs(error) <= allowed);
                  }
              }
          }
    }
  gmp::SetPrecision(old_precision);
}

TEST_CASE("Trrk computes one triangle of Gemm", "[matrix]")
{
  // Larger than a tile of a product, and with a zero corner
  const int64_t n = 70, inner = 41;
  Matrix A(n, inner), B(inner, n), start(n, n);
  for(int64_t j = 0; j < n; ++j)
    {
      for(int64_t k = 0; k < inner; ++k)
        {
          A.Set(j, k, BigFloat(j < 10 && k < 20 ? 0 : 3 * j - 7 * k + 1) / 11);
          B.Set(k, j, BigFloat((5 * j + 13 * k) % 17 - 8) / 7);
        }
      for(int64_t i = 0; i < n; ++i)
        start.Set(i, j, BigFloat(i - 2 * j) / 3);
    }
  const BigFloat alpha(-3);
  for(const BigFloat &beta : {BigFloat(0), BigFloat(2)})
    {
      Matrix whole(start);
      Gemm(Orientation::NORMAL, Orientation::NORMAL, alpha, A, B, beta, whole);
      for(const auto uplo : {UpperOrLower::LOWER, UpperOrLower::UPPER})
        {
          Matrix triangle(start);
          Trrk(uplo, Orientation::NORMAL, Orientation::NORMAL, alpha, A, B,
               beta, triangle);
          int64_t different = 0;
          for(int64_t j = 0; j < n; ++j)
            for(int64_t i = 0; i < n; ++i)
              {
                const bool inside
                  = uplo == UpperOrLower::LOWER ? i >= j : i <= j;
                different
                  += triangle.Get(i, j) != (inside ? whole : start).Get(i, j);
              }
          REQUIRE(different == 0);
        }
    }
}

TEST_CASE("Matrix operations respect view bounds and empty parities",
          "[matrix]")
{
  Matrix A(4, 1);
  for(int i = 0; i < 4; ++i)
    A.Set(i, 0, BigFloat(i));
  Copy(LockedView(A, 0, 0, 3, 1), View(A, 1, 0, 3, 1));
  REQUIRE(A.Get(3, 0) == BigFloat(2));
  REQUIRE_THROWS(View(A, 1, 0, -1, 1));
  REQUIRE_THROWS(LockedView(A, INT64_MAX, 0, 1, 1));
  REQUIRE_THROWS(View(A, 1, 0, 1, 1).Set(1, 0, BigFloat(1)));
  REQUIRE_THROWS(Matrix(-1, 1));

  Matrix basis(0, 4), gram(4, 4);
  Syrk(basis, gram);
  REQUIRE(MaxAbs(gram) == BigFloat(0));
  REQUIRE_THROWS(Gemm(Orientation::NORMAL, Orientation::NORMAL, BigFloat(1),
                      basis, A, BigFloat(0), gram));
}

TEST_CASE("An exception in nested work reaches the caller", "[matrix]")
{
  REQUIRE_THROWS_WITH(parallel_for(8,
                                   [](size_t i) {
                                     parallel_for(3, [&](size_t j) {
                                       if(i == 5 && j == 2)
                                         throw std::runtime_error(
                                           "failed block");
                                     });
                                   }),
                      "failed block");
}

TEST_CASE("Work within a budget", "[matrix]")
{
  const std::vector<size_t> costs{1, 7, 3, 12, 2, 5, 3, 0, 4};
  for(const size_t budget : {0, 6, 10, 100})
    {
      CAPTURE(budget);
      std::mutex mutex;
      std::vector<int> num_calls(costs.size(), 0);
      size_t running = 0, num_running = 0, first = costs.size();
      bool above_budget = false;
      parallel_for_within_budget(costs, budget, [&](const size_t i) {
        {
          const std::lock_guard<std::mutex> lock(mutex);
          ++num_calls.at(i);
          if(first == costs.size())
            first = i;
          running += costs.at(i);
          ++num_running;
          if(running > budget && num_running > 1)
            above_budget = true;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
        const std::lock_guard<std::mutex> lock(mutex);
        running -= costs.at(i);
        --num_running;
      });
      REQUIRE(num_calls == std::vector<int>(costs.size(), 1));
      REQUIRE_FALSE(above_budget);
      // The largest does not fit together with another one
      if(budget <= 10)
        REQUIRE(first == 3);
    }
  parallel_for_within_budget({}, 1, [](size_t) { FAIL(); });
  REQUIRE_THROWS_WITH(
    parallel_for_within_budget(costs, 10,
                               [](const size_t i) {
                                 parallel_for(3, [&](const size_t j) {
                                   if(i == 5 && j == 2)
                                     throw std::runtime_error("failed block");
                                 });
                               }),
    "failed block");
}

TEST_CASE("Weighted sums retain contributions from widely separated points",
          "[matrix]")
{
  // q_0 = (2,1) 2^2048, q_1 = (1,-3) 2^-2048. The weights
  // remove the scales. A single scale for each row loses q_1.
  const BigFloat one(1), zero(0);
  BigFloat large(1);
  mpf_mul_2exp(large.gmp_float.get_mpf_t(), large.gmp_float.get_mpf_t(), 2048);
  const BigFloat small = one / large;
  Matrix A(2, 3), d(5, 1);
  Zero(A);
  Zero(d);
  A.Set(0, 0, 2 * large);
  A.Set(1, 0, large);
  A.Set(0, 1, small);
  A.Set(1, 1, -3 * small);
  d.Set(1, 0, small * small);
  d.Set(2, 0, -large * large);
  const auto weights = LockedView(d, 1, 0, 3, 1);
  const int expected[2][2] = {{3, 5}, {5, -8}};
  for(auto product : {WeightedGram, WeightedGramByTerms})
    {
      Matrix C(4, 4);
      Zero(C);
      auto block = View(C, 0, 2, 2, 2);
      product(one, A, weights, zero, block);
      product(BigFloat(0.5), A, weights, -one, block);
      for(int j = 0; j < 2; ++j)
        for(int i = 0; i < 2; ++i)
          REQUIRE(Abs(C.Get(i, j + 2) + BigFloat(0.5 * expected[i][j]))
                  < limits::Epsilon<BigFloat>() * BigFloat(32));
      REQUIRE(C.Get(2, 0) == zero);
      REQUIRE_THROWS(product(one, A, d, zero, block));
    }
  // A nonsymmetric Y is an off-diagonal block. Each contraction
  // gets subtracted from a different entry of the same column.
  Matrix Y(2, 2);
  Y.Set(0, 0, one);
  Y.Set(0, 1, BigFloat(-2));
  Y.Set(1, 0, BigFloat(3));
  Y.Set(1, 1, BigFloat(4));
  d.Set(1, 0, 11 * large * large);
  d.Set(2, 0, 36 * small * small);
  d.Set(3, 0, one);
  SubtractQuadraticForms(A, Y, View(d, 1, 0, 3, 1));
  REQUIRE(d.Get(1, 0) == large * large);
  REQUIRE(d.Get(2, 0) == 2 * small * small);
  REQUIRE(d.Get(3, 0) == one);
  Matrix empty(0, 3), no_rows(0, 0);
  SubtractQuadraticForms(empty, no_rows, View(d, 1, 0, 3, 1));
  REQUIRE(d.Get(1, 0) == large * large);
}
TEST_CASE("Reject shifted overlap before any write", "[matrix]")
{
  Matrix x(3, 1), a(2, 2);
  for(int i = 0; i < 3; ++i)
    x.Set(i, 0, i + 1);
  Zero(a);
  auto first = View(x, 0, 0, 2, 1), last = View(x, 1, 0, 2, 1);
  REQUIRE_THROWS(Axpy(1, first, last));
  REQUIRE_THROWS(last -= first);
  REQUIRE_THROWS(ColumnDots(a, a, View(a, 0, 0, 2, 1)));
  REQUIRE_THROWS(SumOfHadamardProducts(1, {{first, first}}, last));
  REQUIRE(x.Get(2, 0) == BigFloat(3));
  Axpy(1, last, last);
  REQUIRE(x.Get(2, 0) == BigFloat(6));
}
}
