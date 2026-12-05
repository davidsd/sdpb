#include "sdpb_util/assert.hxx"
#include "catch2/catch_amalgamated.hpp"

#include "sdp_solve/SDP_Solver/run/multimodular/Multimodular_Block_Factor.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/multimodular_blas.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Node_Diag_Exchange.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Trsm_Pool.hxx"
#include "sdp_solve/SDP_Solver/run/step/Q_Solve_Cache.hxx"
#include "unit_tests/util/util.hxx"

#include <El.hpp>

#include <algorithm>
#include <map>

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <string>
#include <random>
#include <utility>
#include <vector>

// Tests for the multimodular BLAS routines:
// - multimodular GEMM, Cholesky and Trsm against El's BigFloat routines;
// - Multimodular_Block_Factor (as used by sdpb --multimodularTrsm) on
//   distributed blocks, with the factor in shared memory or on every rank.

namespace
{
  // log2 |x|, or -infinity for x = 0
  double log2_abs(const El::BigFloat &x)
  {
    if(mpf_sgn(x.gmp_float.get_mpf_t()) == 0)
      return -INFINITY;
    long e;
    const double d = mpf_get_d_2exp(&e, x.gmp_float.get_mpf_t());
    return std::log2(std::abs(d)) + e;
  }

  // Random BigFloat in (-1, 1) times 2^e, e uniform in [-max_shift, 0]
  // (entries of very different sizes in one matrix)
  El::BigFloat random_scaled(std::mt19937_64 &rng, const int max_shift)
  {
    El::BigFloat x = Test_Util::random_bigfloat();
    const int shift = std::uniform_int_distribution<int>(0, max_shift)(rng);
    mpf_div_2exp(x.gmp_float.get_mpf_t(), x.gmp_float.get_mpf_t(), shift);
    return x;
  }

  El::Matrix<El::BigFloat>
  random_scaled_matrix(const int height, const int width, std::mt19937_64 &rng,
                       const int max_shift)
  {
    El::Matrix<El::BigFloat> result(height, width);
    for(int j = 0; j < width; ++j)
      for(int i = 0; i < height; ++i)
        result.Set(i, j, random_scaled(rng, max_shift));
    return result;
  }

  // Well-conditioned symmetric positive definite matrix G G^T + n I
  El::Matrix<El::BigFloat> random_spd(const int n)
  {
    const auto G = Test_Util::random_matrix(n, n);
    El::Matrix<El::BigFloat> S(n, n);
    El::Gemm(El::NORMAL, El::TRANSPOSE, El::BigFloat(1), G, G, El::BigFloat(0),
             S);
    for(int i = 0; i < n; ++i)
      S(i, i) += El::BigFloat(n);
    return S;
  }

  El::BigFloat max_abs(const El::Matrix<El::BigFloat> &A)
  {
    El::BigFloat result = 0;
    for(int j = 0; j < A.Width(); ++j)
      for(int i = 0; i < A.Height(); ++i)
        result = std::max(result, El::Abs(A.CRef(i, j)));
    return result;
  }

  // max_ij |A_ij - B_ij| / max_ij |B_ij|, as log2; only i >= j if lower
  double
  log2_rel_diff(const El::Matrix<El::BigFloat> &A,
                const El::Matrix<El::BigFloat> &B, const bool lower = false)
  {
    REQUIRE(A.Height() == B.Height());
    REQUIRE(A.Width() == B.Width());
    El::BigFloat max_diff = 0, max_B = 0;
    for(int j = 0; j < A.Width(); ++j)
      for(int i = lower ? j : 0; i < A.Height(); ++i)
        {
          max_diff = std::max(max_diff, El::Abs(A.CRef(i, j) - B.CRef(i, j)));
          max_B = std::max(max_B, El::Abs(B.CRef(i, j)));
        }
    if(max_diff == El::BigFloat(0))
      return -INFINITY;
    return log2_abs(max_diff) - log2_abs(max_B);
  }

  bool
  bitwise_equal(const El::Matrix<El::BigFloat> &A,
                const El::Matrix<El::BigFloat> &B, const bool lower = false)
  {
    if(A.Height() != B.Height() || A.Width() != B.Width())
      return false;
    for(int j = 0; j < A.Width(); ++j)
      for(int i = lower ? j : 0; i < A.Height(); ++i)
        if(mpf_cmp(A.CRef(i, j).gmp_float.get_mpf_t(),
                   B.CRef(i, j).gmp_float.get_mpf_t())
           != 0)
          return false;
    return true;
  }

  // Number of entries (i >= j if lower) that differ in any bit
  size_t
  num_bitwise_different(const El::Matrix<El::BigFloat> &A,
                        const El::Matrix<El::BigFloat> &B,
                        const bool lower = false)
  {
    REQUIRE(A.Height() == B.Height());
    REQUIRE(A.Width() == B.Width());
    size_t result = 0;
    for(int j = 0; j < A.Width(); ++j)
      for(int i = lower ? j : 0; i < A.Height(); ++i)
        if(mpf_cmp(A.CRef(i, j).gmp_float.get_mpf_t(),
                   B.CRef(i, j).gmp_float.get_mpf_t())
           != 0)
          ++result;
    return result;
  }

  // Error of C = C0 - A op(B) relative to its term scale:
  // max_ij |C_ij - D_ij| / T_ij as log2, with
  // T_ij = |C0_ij| + k max_l |A_il| max_l |op(B)_lj|
  double
  log2_gemm_scaled_diff(const El::Matrix<El::BigFloat> &C,
                        const El::Matrix<El::BigFloat> &D,
                        const El::Matrix<El::BigFloat> &C0,
                        const El::Matrix<El::BigFloat> &A,
                        const El::Orientation orientation,
                        const El::Matrix<El::BigFloat> &B)
  {
    const int m = A.Height(), k = A.Width(), n = C.Width();
    auto op_B = [&](int l, int j) -> const El::BigFloat & {
      return orientation == El::NORMAL ? B.CRef(l, j) : B.CRef(j, l);
    };
    std::vector<El::BigFloat> max_A(m, El::BigFloat(0)),
      max_B(n, El::BigFloat(0));
    for(int i = 0; i < m; ++i)
      for(int l = 0; l < k; ++l)
        max_A[i] = std::max(max_A[i], El::Abs(A.CRef(i, l)));
    for(int j = 0; j < n; ++j)
      for(int l = 0; l < k; ++l)
        max_B[j] = std::max(max_B[j], El::Abs(op_B(l, j)));
    double result = -INFINITY;
    for(int j = 0; j < n; ++j)
      for(int i = 0; i < m; ++i)
        {
          const El::BigFloat diff = El::Abs(C.CRef(i, j) - D.CRef(i, j));
          if(diff == El::BigFloat(0))
            continue;
          const El::BigFloat scale
            = El::Abs(C0.CRef(i, j)) + El::BigFloat(k) * max_A[i] * max_B[j];
          result = std::max(result, log2_abs(diff) - log2_abs(scale));
        }
    return result;
  }

  // Backward error of a Cholesky factor: max |S - L L^T| / max |S|, log2
  double log2_cholesky_backward_error(const El::Matrix<El::BigFloat> &S,
                                      const El::Matrix<El::BigFloat> &L_full)
  {
    El::Matrix<El::BigFloat> L(L_full);
    El::MakeTrapezoidal(El::LOWER, L);
    El::Matrix<El::BigFloat> LLT(S.Height(), S.Width());
    El::Gemm(El::NORMAL, El::TRANSPOSE, El::BigFloat(1), L, L, El::BigFloat(0),
             LLT);
    return log2_rel_diff(LLT, S);
  }

  // Backward error of a solve: max |B - L X| / (max |L| max |X|), log2
  double log2_solve_backward_error(const El::Matrix<El::BigFloat> &L_full,
                                   const El::Matrix<El::BigFloat> &X,
                                   const El::Matrix<El::BigFloat> &B)
  {
    El::Matrix<El::BigFloat> L(L_full);
    El::MakeTrapezoidal(El::LOWER, L);
    El::Matrix<El::BigFloat> R(B);
    El::Gemm(El::NORMAL, El::NORMAL, El::BigFloat(-1), L, X, El::BigFloat(1),
             R);
    El::BigFloat max_R = 0;
    for(int j = 0; j < R.Width(); ++j)
      for(int i = 0; i < R.Height(); ++i)
        max_R = std::max(max_R, El::Abs(R.CRef(i, j)));
    if(max_R == El::BigFloat(0))
      return -INFINITY;
    return log2_abs(max_R) - log2_abs(max_abs(L)) - log2_abs(max_abs(X));
  }

}

TEST_CASE("multimodular_gemm_sub")
{
  if(El::mpi::Rank() != 0)
    return;
  std::mt19937_64 rng(2);
  const int precision = El::gmp::Precision();
  Multimodular_Blas_Config config;
  config.column_chunk = 64;

  // m, k, n: one chunk and several chunks of columns
  const auto [m, k, n]
    = GENERATE(std::make_tuple(1, 1, 1), std::make_tuple(7, 33, 5),
               std::make_tuple(40, 70, 150));
  const auto orientation = GENERATE(El::NORMAL, El::TRANSPOSE);
  DYNAMIC_SECTION("m=" << m << " k=" << k << " n=" << n
                       << " transpose=" << (orientation == El::TRANSPOSE))
  {
    const auto A = random_scaled_matrix(m, k, rng, 100);
    const auto B = orientation == El::NORMAL
                     ? random_scaled_matrix(k, n, rng, 100)
                     : random_scaled_matrix(n, k, rng, 100);
    const auto C0 = Test_Util::random_matrix(m, n);

    // El's BigFloat Gemm: its rounding errors, ~k 2^-precision max|A| max|B|
    // (|A|, |B| < 1), dominate the difference
    El::Matrix<El::BigFloat> C_ref(C0);
    El::Gemm(El::NORMAL, orientation, El::BigFloat(-1), A, B, El::BigFloat(1),
             C_ref);

    auto C = C0;
    Multimodular_Blas_Timings timings;
    multimodular_gemm_sub(C, A, orientation, B, false, config, timings);
    // Multimodular: |dC_ij| <~ k 2^-(precision + guard) max|A_i.| max|B_.j|
    // plus the rounding of C_ij
    CHECK(log2_rel_diff(C, C_ref) < -precision + std::log2(k) + 4);

    SECTION("FLINT CRT")
    {
      // Both CRTs see the same integers; the BLAS CRT is within its bound
      // of the exact one (blas_residues.hxx), so the results differ by at
      // most the two conversions, 2^-precision of the term scale each.
      auto C_flint = C0;
      auto flint_config = config;
      flint_config.flint_crt = true;
      multimodular_gemm_sub(C_flint, A, orientation, B, false, flint_config,
                            timings);
      CHECK(log2_gemm_scaled_diff(C, C_flint, C0, A, orientation, B)
            < -precision + 2);
      // With limb-aligned t0 they differ only near truncation boundaries,
      // which random entries essentially never hit (before the alignment,
      // most entries differed in the last limb at 768 bits)
      CHECK(num_bitwise_different(C, C_flint) <= size_t(m) * n / 100);
    }
    SECTION("lower_only leaves the strictly upper part")
    {
      auto C_lower = C0;
      multimodular_gemm_sub(C_lower, A, orientation, B, true, config, timings);
      for(int j = 0; j < n; ++j)
        for(int i = 0; i < m; ++i)
          {
            const auto &expected = i >= j ? C.CRef(i, j) : C0.CRef(i, j);
            REQUIRE(mpf_cmp(C_lower.CRef(i, j).gmp_float.get_mpf_t(),
                            expected.gmp_float.get_mpf_t())
                    == 0);
          }
    }
  }
}

// Exact dyadic inputs: no fixed-point truncation, so the only errors are the
// CRT's (blas_residues.hxx) and the roundings of the conversion and of
// C -= c. The result is within ~2^(1-precision) of the term scale of the
// exact answer, but not always equal to the exact answer when it is
// representable: 1 - 1*1 gives 2^-830 at 768 bits and 2^-1086 at 1024 bits,
// with FLINT's exact CRT 0.
TEST_CASE("multimodular_gemm_sub: exact dyadic inputs")
{
  if(El::mpi::Rank() != 0)
    return;
  const int precision = El::gmp::Precision();
  Multimodular_Blas_Config config;
  config.column_chunk = 64;
  Multimodular_Blas_Timings timings;

  // C -= A op(B) with the exact answer `expected`, for the BLAS and FLINT
  // CRTs
  auto check = [&](const El::Matrix<El::BigFloat> &C0,
                   const El::Matrix<El::BigFloat> &A,
                   const El::Orientation orientation,
                   const El::Matrix<El::BigFloat> &B,
                   const El::Matrix<El::BigFloat> &expected) {
    for(const bool flint_crt : {false, true})
      {
        CAPTURE(flint_crt);
        auto C = C0;
        auto c = config;
        c.flint_crt = flint_crt;
        multimodular_gemm_sub(C, A, orientation, B, false, c, timings);
        const double error
          = log2_gemm_scaled_diff(C, expected, C0, A, orientation, B);
        CAPTURE(error);
        CHECK(error < -precision + 2);
      }
  };
  auto scalar = [](const El::BigFloat &x) {
    El::Matrix<El::BigFloat> result(1, 1);
    result.Set(0, 0, x);
    return result;
  };
  auto power_of_2 = [](const long e) {
    El::BigFloat x(1);
    if(e >= 0)
      mpf_mul_2exp(x.gmp_float.get_mpf_t(), x.gmp_float.get_mpf_t(), e);
    else
      mpf_div_2exp(x.gmp_float.get_mpf_t(), x.gmp_float.get_mpf_t(), -e);
    return x;
  };

  SECTION("1 - 1*1 = 0, 0 - 1*1 = -1")
  {
    const auto one = scalar(El::BigFloat(1));
    check(one, one, El::NORMAL, one, scalar(El::BigFloat(0)));
    check(scalar(El::BigFloat(0)), one, El::NORMAL, one,
          scalar(El::BigFloat(-1)));
  }
  SECTION("2^(a+b) - 2^a 2^b = 0")
  {
    for(const auto &[a, b] : {std::pair<long, long>(37, -5),
                              std::pair<long, long>(-200, 3),
                              std::pair<long, long>(64, 64)})
      {
        CAPTURE(a);
        CAPTURE(b);
        check(scalar(power_of_2(a + b)), scalar(power_of_2(a)), El::NORMAL,
              scalar(power_of_2(b)), scalar(El::BigFloat(0)));
        check(scalar(power_of_2(a + b + 1)), scalar(power_of_2(a)),
              El::NORMAL, scalar(power_of_2(b)), scalar(power_of_2(a + b)));
      }
  }
  SECTION("dyadic matrices: C0 = A op(B), A op(B) + 1, 0")
  {
    // Entries u 2^e, u odd < 2^20, |e| <= 40: A op(B) is exact in BigFloat,
    // and every entry is exact in fixed point (spread < 64 guard bits)
    std::mt19937_64 rng(3);
    auto dyadic_matrix = [&rng, &power_of_2](const int height,
                                             const int width) {
      El::Matrix<El::BigFloat> result(height, width);
      for(int j = 0; j < width; ++j)
        for(int i = 0; i < height; ++i)
          {
            const long u = long(rng() % (1 << 20)) | 1;
            const long e = long(rng() % 81) - 40;
            El::BigFloat x = power_of_2(e) * El::BigFloat(double(u));
            result.Set(i, j, (rng() & 1) ? x : -x);
          }
      return result;
    };
    const auto [m, k, n]
      = GENERATE(std::make_tuple(3, 5, 4), std::make_tuple(40, 70, 150));
    const auto orientation = GENERATE(El::NORMAL, El::TRANSPOSE);
    DYNAMIC_SECTION("m=" << m << " k=" << k << " n=" << n << " transpose="
                         << (orientation == El::TRANSPOSE))
    {
      const auto A = dyadic_matrix(m, k);
      const auto B = orientation == El::NORMAL ? dyadic_matrix(k, n)
                                               : dyadic_matrix(n, k);
      El::Matrix<El::BigFloat> AB(m, n);
      El::Gemm(El::NORMAL, orientation, El::BigFloat(1), A, B,
               El::BigFloat(0), AB);
      El::Matrix<El::BigFloat> zero(m, n), ones(m, n), minus_AB(AB);
      El::Zero(zero);
      El::Fill(ones, El::BigFloat(1));
      El::Scale(El::BigFloat(-1), minus_AB);
      auto AB_plus_1 = AB;
      El::Axpy(El::BigFloat(1), ones, AB_plus_1);
      check(AB, A, orientation, B, zero);
      check(AB_plus_1, A, orientation, B, ones);
      check(zero, A, orientation, B, minus_AB);
    }
  }
}

TEST_CASE("multimodular Cholesky and Trsm vs El")
{
  if(El::mpi::Rank() != 0)
    return;
  const int precision = El::gmp::Precision();
  // 1: base case only; 32/33: around the base size; 100: recursion
  const int n = GENERATE(1, 32, 33, 100);
  DYNAMIC_SECTION("n=" << n)
  {
    const auto S = random_spd(n);
    El::Matrix<El::BigFloat> L_el(S);
    El::Cholesky(El::LOWER, L_el);

    Multimodular_Blas_Config config;
    Multimodular_Blas_Timings timings;
    El::Matrix<El::BigFloat> L(S);
    multimodular_cholesky_lower(L, config, timings);

    // Backward error at the level of El's, and the same factor up to
    // rounding (S is well conditioned)
    const double backward_el = log2_cholesky_backward_error(S, L_el);
    const double backward_mm = log2_cholesky_backward_error(S, L);
    CAPTURE(backward_el);
    CAPTURE(backward_mm);
    CHECK(backward_mm < -precision + 8);
    CHECK(log2_rel_diff(L, L_el, true) < -precision + 10);
    // The strictly upper triangle is untouched, as in El::Cholesky
    for(int j = 0; j < n; ++j)
      for(int i = 0; i < j; ++i)
        REQUIRE(L.CRef(i, j) == S.CRef(i, j));

    SECTION("Trsm")
    {
      // Few columns (left-looking) and many (recursive)
      const int width = GENERATE_COPY(1, n / 2 + 1, 3 * n);
      const bool left_looking = GENERATE(true, false);
      DYNAMIC_SECTION("width=" << width << " left_looking=" << left_looking)
      {
        const auto B = Test_Util::random_matrix(n, width);
        El::Matrix<El::BigFloat> X_el(B);
        El::Trsm(El::LEFT, El::LOWER, El::NORMAL, El::NON_UNIT,
                 El::BigFloat(1), L, X_el);

        auto trsm_config = config;
        trsm_config.left_looking = left_looking;
        El::Matrix<El::BigFloat> X(B);
        multimodular_trsm_left_lower(L, X, trsm_config, timings);

        CHECK(log2_solve_backward_error(L, X, B) < -precision + 8);
        CHECK(log2_rel_diff(X, X_el) < -precision + 10);

        auto flint_config = trsm_config;
        flint_config.flint_crt = true;
        El::Matrix<El::BigFloat> X_flint(B);
        multimodular_trsm_left_lower(L, X_flint, flint_config, timings);
        // Same algorithm, CRT within its bound: as close as to El's X, and
        // bitwise equal except at rare truncation boundaries (see the GEMM)
        CHECK(log2_rel_diff(X, X_flint) < -precision + 10);
        CHECK(num_bitwise_different(X, X_flint) <= size_t(n) * width / 100);
      }
    }
  }
}

// B's zero structure. The Trsm skips B's zero columns and starts
// each group's products at its first nonzero row, and multimodular_gemm_sub
// skips op(B)'s zero columns. Each column's result must not depend on the
// columns solved with it: the whole solve, each column alone and a
// column-permuted solve give the same bits; zero columns and the rows above
// each column's first nonzero row stay exact zeros.
TEST_CASE("multimodular Trsm and GEMM: B's zero structure")
{
  if(El::mpi::Rank() != 0)
    return;
  const int precision = El::gmp::Precision();
  const int n = GENERATE(33, 100);
  const int width = GENERATE_COPY(n / 2 + 1, 3 * n);
  const bool left_looking = GENERATE(true, false);
  DYNAMIC_SECTION("n=" << n << " width=" << width
                       << " left_looking=" << left_looking)
  {
    std::mt19937_64 rng(1315 + n + width);
    // a deep copy of column j (constructing from a view's temporary would
    // move the view, and solving it would overwrite M)
    const auto column = [](const El::Matrix<El::BigFloat> &M, const int j) {
      El::Matrix<El::BigFloat> c(M.Height(), 1);
      for(int i = 0; i < M.Height(); ++i)
        c.Set(i, 0, M.CRef(i, j));
      return c;
    };
    Multimodular_Blas_Config config;
    config.left_looking = left_looking;
    Multimodular_Blas_Timings timings;
    El::Matrix<El::BigFloat> L(random_spd(n));
    multimodular_cholesky_lower(L, config, timings);
    // first nonzero rows: zero columns, row 0, and rows in every panel, in
    // mixed order
    std::vector<int> first(width);
    for(int j = 0; j < width; ++j)
      first[j] = j % 5 == 0 ? n : int(rng() % n);
    El::Matrix<El::BigFloat> B(n, width);
    for(int j = 0; j < width; ++j)
      for(int i = 0; i < n; ++i)
        B.Set(i, j,
              i < first[j] || (i > first[j] && rng() % 3 == 0)
                ? El::BigFloat(0)
                : random_scaled(rng, 20));

    El::Matrix<El::BigFloat> X(B);
    multimodular_trsm_left_lower(L, X, config, timings);
    CHECK(log2_solve_backward_error(L, X, B) < -precision + 8);
    for(int j = 0; j < width; ++j)
      for(int i = 0; i < std::min(first[j], n); ++i)
        REQUIRE(mpf_sgn(X.CRef(i, j).gmp_float.get_mpf_t()) == 0);

    // The variant as chosen for the whole width, for the single columns
    const bool whole_left_looking
      = left_looking && width <= config.left_looking_max_ratio * n;
    auto column_config = config;
    if(whole_left_looking)
      column_config.left_looking_max_ratio = 1e300;
    else
      column_config.left_looking = false;
    for(int j = 0; j < width; j += 7)
      {
        El::Matrix<El::BigFloat> x = column(B, j);
        multimodular_trsm_left_lower(L, x, column_config, timings);
        CAPTURE(j);
        REQUIRE(num_bitwise_different(x, column(X, j)) == 0);
      }
    std::vector<int> perm(width);
    for(int j = 0; j < width; ++j)
      perm[j] = j;
    std::shuffle(perm.begin(), perm.end(), rng);
    El::Matrix<El::BigFloat> Bp(n, width), Xp_back(n, width);
    for(int j = 0; j < width; ++j)
      for(int i = 0; i < n; ++i)
        Bp.Set(i, j, B.CRef(i, perm[j]));
    multimodular_trsm_left_lower(L, Bp, column_config, timings);
    for(int j = 0; j < width; ++j)
      for(int i = 0; i < n; ++i)
        Xp_back.Set(i, perm[j], Bp.CRef(i, j));
    CHECK(num_bitwise_different(Xp_back, X) == 0);

    // GEMM: C -= A B with B's zero columns, whole against column by column
    const auto A = random_scaled_matrix(n, n, rng, 20);
    const auto C0 = Test_Util::random_matrix(n, width);
    El::Matrix<El::BigFloat> C(C0);
    multimodular_gemm_sub(C, A, El::NORMAL, B, false, config, timings);
    for(int j = 0; j < width; j += 7)
      {
        El::Matrix<El::BigFloat> c = column(C0, j);
        multimodular_gemm_sub(c, A, El::NORMAL, column(B, j), false, config,
                              timings);
        CAPTURE(j);
        REQUIRE(num_bitwise_different(c, column(C, j)) == 0);
        // a zero column of B leaves its column of C as it was
        if(first[j] == n)
          REQUIRE(num_bitwise_different(c, column(C0, j)) == 0);
      }
  }
}

TEST_CASE("check_multimodular_precision")
{
  // The double residues and CRT are exact up to 3200 bits (GMP precisions
  // are multiples of 64), computed from FLINT's prime choice
  const Multimodular_Blas_Config config;
  for(const long precision : {64, 768, 1024, 2048, 3200})
    {
      INFO("precision=" << precision);
      REQUIRE_NOTHROW(check_multimodular_precision(config, precision));
    }
  for(const long precision : {3264, 4096})
    {
      INFO("precision=" << precision);
      REQUIRE_THROWS(check_multimodular_precision(config, precision));
    }
}

TEST_CASE("Multimodular_Block_Factor")
{
  // A block on all ranks (one node in tests), or on each rank alone
  const bool all_ranks = GENERATE(true, false);
  // n=300 is above Multimodular_Blas_Config::distributed_min_size: the
  // Cholesky is split over the grid
  const int n = GENERATE(20, 300);
  const int width = 40;
  DYNAMIC_SECTION("all_ranks=" << all_ranks << " n=" << n)
  {
    const El::Grid grid(all_ranks ? El::mpi::COMM_WORLD : El::mpi::COMM_SELF);
    const int precision = El::gmp::Precision();

    // Same S and B on all ranks of the grid: generated on its root
    El::DistMatrix<El::BigFloat, El::CIRC, El::CIRC> S_root(n, n, grid),
      B_root(n, width, grid);
    if(S_root.CrossRank() == S_root.Root())
      {
        S_root.Matrix() = random_spd(n);
        B_root.Matrix() = Test_Util::random_matrix(n, width);
      }
    const El::DistMatrix<El::BigFloat> S(S_root), B(B_root);

    // El reference
    El::DistMatrix<El::BigFloat> L_el(S), X_el(B);
    El::Cholesky(El::LOWER, L_el);
    El::Trsm(El::LEFT, El::LOWER, El::NORMAL, El::NON_UNIT, El::BigFloat(1),
             L_el, X_el);

    Timers timers;
    std::vector<El::Matrix<El::BigFloat>> L_results, X_results;
    for(const bool allow_shared : {true, false})
      {
        CAPTURE(allow_shared);
        Multimodular_Block_Factor factor(S, Multimodular_Blas_Config(),
                                         allow_shared);
        REQUIRE(factor.shared() == allow_shared);
        El::DistMatrix<El::BigFloat> L(grid), X(B);
        if(!allow_shared)
          L.Align(grid.Height() - 1, grid.Width() - 1);
        factor.cholesky(S, L, timers);
        factor.solve(X, timers);

        El::DistMatrix<El::BigFloat, El::STAR, El::STAR> L_star(L), X_star(X),
          L_el_star(L_el), X_el_star(X_el), S_star(S), B_star(B);
        // Upper triangle as El::Cholesky leaves it
        for(int j = 0; j < n; ++j)
          for(int i = 0; i < j; ++i)
            REQUIRE(L_star.Matrix().CRef(i, j) == S_star.Matrix().CRef(i, j));
        CHECK(log2_cholesky_backward_error(S_star.Matrix(), L_star.Matrix())
              < -precision + 8);
        CHECK(log2_rel_diff(L_star.Matrix(), L_el_star.Matrix(), true)
              < -precision + 10);
        CHECK(log2_solve_backward_error(L_star.Matrix(), X_star.Matrix(),
                                        B_star.Matrix())
              < -precision + 8);
        CHECK(log2_rel_diff(X_star.Matrix(), X_el_star.Matrix())
              < -precision + 10);
        L_results.push_back(L_star.Matrix());
        X_results.push_back(X_star.Matrix());
      }
    // Shared-memory and per-rank factors: the same arithmetic
    REQUIRE(bitwise_equal(L_results.at(0), L_results.at(1)));
    REQUIRE(bitwise_equal(X_results.at(0), X_results.at(1)));
  }
}

TEST_CASE("Trsm_Pool")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int rank = El::mpi::Rank(El::mpi::COMM_WORLD);
  // 6 ranks (CTest): a 2-rank grid and 4 helpers; fewer ranks: all in the grid
  const int grid_size = size >= 4 ? 2 : size;
  // n=300 with 700 columns: left-looking Trsm with shared residues of L;
  // n=20: recursive Trsm (350 columns per rank > 2 n)
  const int n = GENERATE(20, 300);
  const int width = 700;
  DYNAMIC_SECTION("n=" << n << " grid_size=" << grid_size << " of " << size)
  {
    const bool in_grid = rank < grid_size;
    MPI_Comm sub;
    MPI_Comm_split(MPI_COMM_WORLD, in_grid ? 0 : MPI_UNDEFINED, rank, &sub);

    // small chunks, so that the helpers get columns before the grid's ranks
    // have taken them all
    setenv("SDPB_TEST_HOOKS", "trsm_pool_chunk=8", 1);
    const Multimodular_Blas_Config config;
    const std::vector<Trsm_Pool::Spec> specs{{0, n, width, grid_size, 0, 0}};
    Trsm_Pool pool(El::mpi::COMM_WORLD, specs, config, {{n}});
    unsetenv("SDPB_TEST_HOOKS");
    const Trsm_Pool::Slot *slot = pool.find(0);
    REQUIRE(slot != nullptr);
    REQUIRE(pool.find(1) == nullptr);

    Timers timers;
    Flat_Matrix_Workspace workspace;
    for(int round = 0; round < 2; ++round)
      {
        CAPTURE(round);
        pool.begin_iteration();
        if(in_grid)
          {
            const El::mpi::Comm comm(sub);
            const El::Grid grid(comm);
            El::DistMatrix<El::BigFloat, El::CIRC, El::CIRC> S_root(n, n, grid),
              B_root(n, width, grid);
            if(S_root.CrossRank() == S_root.Root())
              {
                S_root.Matrix() = random_spd(n);
                B_root.Matrix() = Test_Util::random_matrix(n, width);
              }
            const El::DistMatrix<El::BigFloat> S(S_root), B(B_root);

            // unpooled reference (shared window on the grid)
            El::DistMatrix<El::BigFloat> L_ref(grid), X_ref(B);
            {
              Multimodular_Block_Factor factor(S, config);
              factor.cholesky(S, L_ref, timers);
              factor.solve(X_ref, timers);
            }
            // pooled
            El::DistMatrix<El::BigFloat> L(grid), X(B);
            {
              Multimodular_Block_Factor factor(S, config, true, &pool, slot);
              REQUIRE(factor.shared());
              factor.cholesky(S, L, timers);
              factor.solve(X, timers);
            }
            pool.help(config, timers, workspace);

            El::DistMatrix<El::BigFloat, El::STAR, El::STAR> L_star(L),
              X_star(X), L_ref_star(L_ref), X_ref_star(X_ref);
            REQUIRE(bitwise_equal(L_star.Matrix(), L_ref_star.Matrix()));
            REQUIRE(bitwise_equal(X_star.Matrix(), X_ref_star.Matrix()));
          }
        else
          pool.help(config, timers, workspace);
      }
    // with helper ranks, some of B's columns were solved outside the grid
    long helped_local = pool.helped_columns, helped = 0;
    MPI_Allreduce(&helped_local, &helped, 1, MPI_LONG, MPI_SUM,
                  MPI_COMM_WORLD);
    if(size > grid_size)
      CHECK(helped > 0);
    else
      CHECK(helped == 0);
    if(in_grid)
      MPI_Comm_free(&sub);
  }
}

TEST_CASE("Trsm_Pool residue tasks with a split window")
{
  const El::mpi::Comm self(MPI_COMM_SELF);
  const Multimodular_Blas_Config config;
  // group 0: blocks of 4 (unpooled) and 9 (pooled) rows, window height 5;
  // group 1: one pooled block of 6 rows, window height 2
  const std::vector<std::vector<int>> heights{{4, 9}, {6}};
  const std::vector<long> window_height{5, 2};
  const int width = 3;
  const std::vector<Trsm_Pool::Spec> specs{{1, 9, width, 2, 0, 1},
                                           {2, 6, width, 2, 1, 0}};
  Trsm_Pool pool(self, specs, config, heights);
  // rows of each pooled block written (count), and the residue row of each
  std::map<size_t, std::vector<int>> count, residue_row;
  for(const auto &spec : specs)
    {
      count[spec.global_index].assign(spec.n, 0);
      residue_row[spec.global_index].assign(spec.n, -1);
    }
  const size_t passes = 4; // ceil(13 / 5) = 3, ceil(6 / 2) = 3: one spare
  for(size_t pass = 0; pass < passes; ++pass)
    {
      CAPTURE(pass);
      pool.begin_residue_call();
      std::vector<const Trsm_Pool::Slot *> active;
      for(const auto &spec : specs)
        {
          const Trsm_Pool::Slot *slot = pool.find(spec.global_index);
          REQUIRE(slot != nullptr);
          const long h = window_height.at(spec.group_index);
          if(pool.residue_task(*slot, long(pass) * h, h).active)
            {
              pool.reset_residues(*slot);
              pool.open_residues(*slot);
            }
        }
      pool.help_residues(
        pass, width,
        [&](const size_t group) { return window_height.at(group); },
        [&](const Trsm_Pool::Slot &slot, const Trsm_Pool::Residue_Task &task,
            const int c0, const int c1) {
          REQUIRE(task.active);
          if(c0 != 0)
            return;
          for(int e = 0; e < task.height; ++e)
            {
              const int row = task.row_begin + e;
              ++count.at(slot.spec.global_index).at(row);
              residue_row.at(slot.spec.global_index).at(row)
                = int(pass * window_height.at(slot.spec.group_index))
                  + task.residue_row_begin + e;
            }
          REQUIRE(c1 <= width);
        });
    }
  // group 0 stacks rows 0-3 of block 0 and then block 1: block 1's row r is
  // the group's row 4 + r; group 1's row r is block 2's row r
  for(int r = 0; r < 9; ++r)
    {
      CAPTURE(r);
      CHECK(count.at(1).at(r) == 1);
      CHECK(residue_row.at(1).at(r) == 4 + r);
    }
  for(int r = 0; r < 6; ++r)
    {
      CAPTURE(r);
      CHECK(count.at(2).at(r) == 1);
      CHECK(residue_row.at(2).at(r) == r);
    }
}

// Cholesky of a distributed matrix (SDPB's Q) with the trailing
// update by multimodular BLAS, against El::Cholesky(UPPER) on the same grid.
TEST_CASE("multimodular_cholesky_upper_dist vs El")
{
  const int precision = El::gmp::Precision();
  const El::Grid grid(El::mpi::COMM_WORLD);
  const int n = GENERATE(50, 130, 300);
  // 0: well conditioned; 1: D S D with D_ii = 2^(-i/2), condition ~2^n
  const int scaled = GENERATE(0, 1);
  DYNAMIC_SECTION("n=" << n << " scaled=" << scaled)
  {
    // The same matrix on every rank: built on rank 0, spread from [CIRC,CIRC]
    El::DistMatrix<El::BigFloat, El::CIRC, El::CIRC> S_circ(n, n, grid);
    if(S_circ.CrossRank() == S_circ.Root())
      {
        auto S = random_spd(n);
        if(scaled)
          for(int j = 0; j < n; ++j)
            for(int i = 0; i < n; ++i)
              mpf_div_2exp(S.Ref(i, j).gmp_float.get_mpf_t(),
                           S.CRef(i, j).gmp_float.get_mpf_t(), (i + j) / 2);
        S_circ.Matrix() = S;
      }
    const El::DistMatrix<El::BigFloat> S(S_circ);
    El::DistMatrix<El::BigFloat> U_el(S);
    El::Cholesky(El::UPPER, U_el);
    const El::DistMatrix<El::BigFloat, El::STAR, El::STAR> U_el_star(U_el),
      S_star(S);

    const int block_size = GENERATE(32, 64, 128);
    const bool mm_diag = GENERATE(false, true);
    DYNAMIC_SECTION("block_size=" << block_size << " mm_diag=" << mm_diag)
    {
      El::DistMatrix<El::BigFloat> U(S);
      Multimodular_Blas_Config config;
      Multimodular_Cholesky_Dist_Timings timings;
      multimodular_cholesky_upper_dist(U, block_size, mm_diag, config,
                                       timings);
      const El::DistMatrix<El::BigFloat, El::STAR, El::STAR> U_star(U);
      const auto &a = U_star.LockedMatrix();
      const auto &b = U_el_star.LockedMatrix();
      // Column by column (the scaled case spans ~2^(n/2) between columns):
      // max_i |U_ij - U_el_ij| / max_i |U_el_ij| over the upper triangle
      double worst = -INFINITY;
      for(int j = 0; j < n; ++j)
        {
          El::BigFloat max_diff = 0, max_b = 0;
          for(int i = 0; i <= j; ++i)
            {
              max_diff
                = std::max(max_diff, El::Abs(a.CRef(i, j) - b.CRef(i, j)));
              max_b = std::max(max_b, El::Abs(b.CRef(i, j)));
            }
          if(max_diff != El::BigFloat(0))
            worst = std::max(worst, log2_abs(max_diff) - log2_abs(max_b));
        }
      CAPTURE(worst);
      CHECK(worst < -precision + 16);
      // The strictly lower triangle is untouched, as in El::Cholesky(UPPER)
      for(int j = 0; j < n; ++j)
        for(int i = j + 1; i < n; ++i)
          REQUIRE(a.CRef(i, j) == S_star.LockedMatrix().CRef(i, j));
    }
  }
}

namespace
{
  // k > 0: split this host's ranks into k contiguous "nodes" for
  // Node_Diag_Exchange; 0: Environment's nodes (one per host here)
  void set_test_nodes(const int k)
  {
    const int size = El::mpi::Size();
    node_diag_exchange_test_node()
      = k > 0 ? El::mpi::Rank() / ((size + k - 1) / k) : -1;
  }
}

// with node_mode = mmq_node_diag each diagonal block is gathered
// once per node into node-shared memory, and with mmq_node_factor (mm_diag)
// its factorization is shared among the node's ranks. The factor must be bit
// for bit the one of node_mode = 0, on any grid shape and any split of the
// ranks into nodes (set_test_nodes() makes several "nodes" on one host;
// without it, the ranks of one host are one node).
TEST_CASE("multimodular_cholesky_upper_dist: node modes give the same bits")
{
  const int size = El::mpi::Size();
  const int n = GENERATE(37, 130);
  // grid height: 0 = El's default, 1, size
  const int height = GENERATE(0, 1, -1);
  const int fake_nodes = GENERATE(0, 2, 3);
  DYNAMIC_SECTION("n=" << n << " height=" << height
                       << " fake_nodes=" << fake_nodes)
  {
    const El::Grid grid
      = height == 0 ? El::Grid(El::mpi::COMM_WORLD)
                    : El::Grid(El::mpi::COMM_WORLD, height > 0 ? 1 : size);
    El::DistMatrix<El::BigFloat, El::CIRC, El::CIRC> S_circ(n, n, grid);
    if(S_circ.CrossRank() == S_circ.Root())
      S_circ.Matrix() = random_spd(n);
    const El::DistMatrix<El::BigFloat> S(S_circ);

    const int block_size = GENERATE(32, 64);
    const bool mm_diag = GENERATE(false, true);
    const int node_mode = GENERATE(mmq_node_diag, mmq_node_factor,
                                   mmq_node_diag | mmq_node_factor);
    DYNAMIC_SECTION("block_size=" << block_size << " mm_diag=" << mm_diag
                                  << " node_mode=" << node_mode)
    {
      Multimodular_Blas_Config config;
      Multimodular_Cholesky_Dist_Timings t0, t1;
      El::DistMatrix<El::BigFloat> U0(S), U1(S);
      multimodular_cholesky_upper_dist(U0, block_size, mm_diag, config, t0,
                                       nullptr, 0);
      set_test_nodes(fake_nodes);
      multimodular_cholesky_upper_dist(U1, block_size, mm_diag, config, t1,
                                       nullptr, node_mode);
      set_test_nodes(0);
      // all entries, both triangles
      const int same = bitwise_equal(U0.LockedMatrix(), U1.LockedMatrix());
      REQUIRE(El::mpi::AllReduce(same, El::mpi::MIN, El::mpi::COMM_WORLD)
              == 1);
    }
  }
}

// Q_Solve_Cache (--qSolveCache) is El::cholesky::SolveAfter(
// UPPER, NORMAL) with the diagonal blocks' copies kept: the same bits, for
// one and two solves with the same factor, El's copies or one per node.
TEST_CASE("Q_Solve_Cache: El's SolveAfter, the same bits")
{
  const int size = El::mpi::Size();
  // 300: three of El's 128-row blocks, the last one partial
  const int n = GENERATE(37, 130, 300);
  const int height = GENERATE(0, 1, -1);
  const int fake_nodes = GENERATE(0, 2);
  DYNAMIC_SECTION("n=" << n << " height=" << height
                       << " fake_nodes=" << fake_nodes)
  {
    const El::Grid grid
      = height == 0 ? El::Grid(El::mpi::COMM_WORLD)
                    : El::Grid(El::mpi::COMM_WORLD, height > 0 ? 1 : size);
    El::DistMatrix<El::BigFloat, El::CIRC, El::CIRC> S_circ(n, n, grid),
      b_circ(n, 1, grid);
    if(S_circ.CrossRank() == S_circ.Root())
      {
        S_circ.Matrix() = random_spd(n);
        const auto r = random_spd(n);
        for(int i = 0; i < n; ++i)
          b_circ.Matrix()(i, 0) = r.CRef(i, (i * 7) % n);
      }
    El::DistMatrix<El::BigFloat> U(S_circ);
    El::Cholesky(El::UPPER, U);
    const El::DistMatrix<El::BigFloat> b(b_circ);
    El::DistMatrix<El::BigFloat> x_el(b);
    El::cholesky::SolveAfter(El::UPPER, El::NORMAL, U, x_el);

    set_test_nodes(fake_nodes);
    for(const bool node_shared : {false, true})
      {
        Q_Solve_Cache cache(node_shared), flat_cache(node_shared);
        const Flat_Block flat(U);
        for(int solve = 0; solve < 2; ++solve)
          {
            El::DistMatrix<El::BigFloat> x(b);
            cache.solve(U, x);
            El::DistMatrix<El::BigFloat> xf(b);
            flat_cache.solve(flat, xf);
            REQUIRE(
              El::mpi::AllReduce(
                bitwise_equal(xf.LockedMatrix(), x_el.LockedMatrix()) ? 1 : 0,
                El::mpi::MIN, El::mpi::COMM_WORLD)
              == 1);
            const int same = bitwise_equal(x.LockedMatrix(), x_el.LockedMatrix());
            CAPTURE(node_shared);
            CAPTURE(solve);
            REQUIRE(El::mpi::AllReduce(same, El::mpi::MIN, El::mpi::COMM_WORLD)
                    == 1);
          }
      }
    set_test_nodes(0);
  }
}

// a pooled block whose Cholesky fails (the precision ladder,
// config.collective_failure): every rank of its grid throws, not only the
// grid's rank 0 that computes the failing base block, and after abandon()
// the helpers' help() returns instead of waiting for the block. A second
// round with a positive definite matrix then works as usual.
TEST_CASE("Trsm_Pool failed Cholesky")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int rank = El::mpi::Rank(El::mpi::COMM_WORLD);
  const int grid_size = size >= 4 ? 2 : size;
  const int n = 20, width = 50;
  const bool in_grid = rank < grid_size;
  MPI_Comm sub;
  MPI_Comm_split(MPI_COMM_WORLD, in_grid ? 0 : MPI_UNDEFINED, rank, &sub);
  Multimodular_Blas_Config config;
  config.collective_failure = true;
  const std::vector<Trsm_Pool::Spec> specs{{0, n, width, grid_size, 0, 0}};
  Trsm_Pool pool(El::mpi::COMM_WORLD, specs, config, {{n}});
  const Trsm_Pool::Slot *slot = pool.find(0);
  REQUIRE(slot != nullptr);
  Timers timers;
  Flat_Matrix_Workspace workspace;
  for(int round = 0; round < 2; ++round)
    {
      CAPTURE(round);
      const bool fail = round == 0;
      pool.begin_iteration();
      if(in_grid)
        {
          const El::mpi::Comm comm(sub);
          const El::Grid grid(comm);
          El::DistMatrix<El::BigFloat, El::CIRC, El::CIRC> S_root(n, n, grid),
            B_root(n, width, grid);
          if(S_root.CrossRank() == S_root.Root())
            {
              S_root.Matrix() = random_spd(n);
              if(fail)
                // not positive definite
                S_root.Matrix().Set(n / 2, n / 2, El::BigFloat(-1));
              B_root.Matrix() = Test_Util::random_matrix(n, width);
            }
          const El::DistMatrix<El::BigFloat> S(S_root), B(B_root);
          El::DistMatrix<El::BigFloat> L(grid), X(B);
          Multimodular_Block_Factor factor(S, config, true, &pool, slot);
          REQUIRE(factor.pool_slot() == slot);
          if(fail)
            {
              bool threw = false;
              try
                {
                  factor.cholesky(S, L, timers);
                }
              catch(std::exception &)
                {
                  threw = true;
                  pool.abandon(*slot);
                }
              // on every rank of the grid
              CHECK(threw);
            }
          else
            {
              factor.cholesky(S, L, timers);
              factor.solve(X, timers);
              El::DistMatrix<El::BigFloat> L_ref(grid), X_ref(B);
              Multimodular_Block_Factor reference(S, config);
              reference.cholesky(S, L_ref, timers);
              reference.solve(X_ref, timers);
              El::DistMatrix<El::BigFloat, El::STAR, El::STAR> X_star(X),
                X_ref_star(X_ref);
              REQUIRE(bitwise_equal(X_star.Matrix(), X_ref_star.Matrix()));
            }
        }
      // returns once the block is done or abandoned
      pool.help(config, timers, workspace);
      El::mpi::Barrier(El::mpi::COMM_WORLD);
    }
  if(in_grid)
    MPI_Comm_free(&sub);
}

// a failed Cholesky (the precision fall-back's signal) must be
// cheap to catch. THROW keeps the stacktrace's addresses and symbolizes it
// only in what(); symbolizing at the throw took ~30 s with the addr2line
// backend (two addr2line processes per frame).
TEST_CASE("multimodular Cholesky: not positive definite")
{
  if(El::mpi::Rank() != 0)
    return;
  // 100: the failing pivot is in a base case below two levels of recursion
  const int n = 100;
  auto S = random_spd(n);
  S.Set(70, 70, El::BigFloat(-1));
  Multimodular_Blas_Config config;
  Multimodular_Blas_Timings timings;
  El::Matrix<El::BigFloat> L(S);
  bool threw = false;
  const auto start = std::chrono::steady_clock::now();
  try
    {
      multimodular_cholesky_lower(L, config, timings);
    }
  catch(std::runtime_error &e)
    {
      threw = true;
      const double seconds = std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - start)
                               .count();
      CAPTURE(seconds);
      CHECK(seconds < 2);
      const std::string message = exception_message(e);
      CAPTURE(message);
      CHECK(message.find("not positive definite") != std::string::npos);
      CHECK(message.find("Stacktrace") == std::string::npos);
      // what() is the message followed by the stacktrace, as before
      const std::string what = e.what();
      CHECK(what.compare(0, message.size(), message) == 0);
      CHECK(what.compare(message.size(), 13, "\nStacktrace:\n") == 0);
    }
  CHECK(threw);
}
