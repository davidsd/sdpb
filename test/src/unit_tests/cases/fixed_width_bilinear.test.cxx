#include "catch2/catch_amalgamated.hpp"

#include "sdp_solve/SDP_Solver/run/compute_bilinear_pairings/fixed_width.hxx"
#include "sdpb_util/copy_matrix.hxx"
#include "sdpb_util/fixed_width/bigfloat.hxx"
#include "sdpb_util/fixed_width/distributed.hxx"
#include "unit_tests/util/util.hxx"

#include <El.hpp>

#include <utility>
#include <vector>

// fixed_width_bilinear's pairings
// (Fixed_Width_Bilinear::compute) against the El BigFloat formulas of
// compute_A_X_inv / compute_A_Y on the same matrices:
//  - the same layout (sub-blocks, A_Y's transposes, alignments) and values
//    to El's own rounding;
//  - at least as accurate as El, measured against the fixed-width pairings
//    at two more limbs;
//  - bit for bit the same on every grid shape (the columns of T and Y_Q are
//    split over a grid's ranks, the accumulator is exact);
//  - the BigFloat <-> F<L> conversions exact.

namespace
{
  using Pairings = Fixed_Width_Bilinear::Pairings;

  // The same matrix on every rank: random (spd: G G^T + n I) on rank 0,
  // broadcast
  El::Matrix<El::BigFloat> same_matrix(const int h, const int w,
                                       const bool spd)
  {
    El::Matrix<El::BigFloat> M(h, spd ? h : w);
    if(El::mpi::Rank() == 0)
      {
        const auto G = Test_Util::random_matrix(h, w);
        if(spd)
          {
            El::Gemm(El::NORMAL, El::TRANSPOSE, El::BigFloat(1), G, G,
                     El::BigFloat(0), M);
            for(int i = 0; i < h; ++i)
              M(i, i) += El::BigFloat(h);
          }
        else
          M = G;
      }
    El::mpi::Broadcast(M.Buffer(), M.Height() * M.Width(), 0,
                       El::mpi::COMM_WORLD);
    return M;
  }

  // compute_A_X_inv and compute_A_Y, with block sizes and dims given
  void el_pairings(const std::vector<size_t> &block_sizes,
                   const std::vector<size_t> &dims,
                   const std::vector<El::DistMatrix<El::BigFloat>> &X_cholesky,
                   const std::vector<El::DistMatrix<El::BigFloat>> &Y,
                   const std::vector<El::DistMatrix<El::BigFloat>> &bases,
                   Pairings &A_X_inv, Pairings &A_Y)
  {
    A_X_inv[0].resize(bases.size());
    A_X_inv[1].resize(bases.size());
    A_Y[0].resize(bases.size() / 2);
    A_Y[1].resize(bases.size() / 2);
    for(size_t index = 0; index < bases.size(); ++index)
      {
        auto &block(bases[index]);
        const size_t block_size = block_sizes[index / 2],
                     dim = dims[index / 2], parity = index % 2,
                     Q_index = index / 2;
        {
          El::DistMatrix<El::BigFloat> temp_space(block),
            A_X_inv_matrix(block.Width(), block.Width(), block.Grid());
          El::Trsm(El::LeftOrRight::LEFT, El::UpperOrLowerNS::LOWER,
                   El::Orientation::NORMAL, El::UnitOrNonUnit::NON_UNIT,
                   El::BigFloat(1), X_cholesky[index], temp_space, false,
                   El::TRSM_LARGE);
          El::Zero(A_X_inv_matrix);
          El::Syrk(El::UpperOrLowerNS::LOWER, El::Orientation::TRANSPOSE,
                   El::BigFloat(1), temp_space, El::BigFloat(0),
                   A_X_inv_matrix);
          El::MakeSymmetric(El::UpperOrLower::LOWER, A_X_inv_matrix);
          auto &out = A_X_inv[parity][Q_index];
          out.resize(dim);
          for(size_t c = 0; c < dim; ++c)
            for(size_t r = 0; r < dim; ++r)
              {
                El::DistMatrix<El::BigFloat> sub(
                  El::View(A_X_inv_matrix, c * block_size, r * block_size,
                           block_size, block_size));
                out[c].emplace_back(block_size, block_size, block.Grid());
                out[c].back().Align(0, 0);
                El::Copy(sub, out[c].back());
              }
        }
        {
          El::DistMatrix<El::BigFloat> Y_Q(block),
            A_Y_matrix(block.Width(), block.Width(), block.Grid());
          El::Gemm(El::NORMAL, El::NORMAL, El::BigFloat(1), Y[index], block,
                   El::BigFloat(0), Y_Q);
          El::Gemm(El::TRANSPOSE, El::NORMAL, El::BigFloat(1), block, Y_Q,
                   El::BigFloat(0), A_Y_matrix);
          El::MakeSymmetric(El::UpperOrLower::LOWER, A_Y_matrix);
          auto &out = A_Y[parity][Q_index];
          out.resize(dim);
          for(size_t c = 0; c < dim; ++c)
            for(size_t r = 0; r < dim; ++r)
              {
                El::DistMatrix<El::BigFloat> sub(
                  El::LockedView(A_Y_matrix, c * block_size, r * block_size,
                                 block_size, block_size));
                out[c].emplace_back(block_size, block_size, block.Grid());
                El::Transpose(sub, out[c].back());
              }
          }
      }
  }

  // max over entries |A - B|, and max |A|, over all ranks (entries compared
  // through their global indices, so the grids may differ)
  struct Diff
  {
    double max_diff = 0, max_abs = 0;
    bool same_shape = true, bitwise = true;
  };
  void add_diff(const El::DistMatrix<El::BigFloat> &A,
                const El::DistMatrix<El::BigFloat> &B, Diff &d)
  {
    if(A.Height() != B.Height() || A.Width() != B.Width()
       || A.ColAlign() != B.ColAlign() || A.RowAlign() != B.RowAlign())
      {
        d.same_shape = false;
        return;
      }
    El::DistMatrix<El::BigFloat, El::STAR, El::STAR> As(A), Bs(B);
    for(El::Int j = 0; j < A.Width(); ++j)
      for(El::Int i = 0; i < A.Height(); ++i)
        {
          const El::BigFloat &a = As.GetLocalCRef(i, j),
                             &b = Bs.GetLocalCRef(i, j);
          if(a != b)
            d.bitwise = false;
          d.max_diff = std::max(d.max_diff, std::abs(double(El::BigFloat(
                                              (a - b) * El::BigFloat(1)))));
          d.max_abs = std::max(d.max_abs, std::abs(double(a)));
        }
  }
  Diff compare(const Pairings &A, const Pairings &B)
  {
    Diff d;
    for(size_t parity = 0; parity < 2; ++parity)
      {
        if(A[parity].size() != B[parity].size())
          {
            d.same_shape = false;
            return d;
          }
        for(size_t q = 0; q < A[parity].size(); ++q)
          {
            if(A[parity][q].size() != B[parity][q].size())
              {
                d.same_shape = false;
                return d;
              }
            for(size_t c = 0; c < A[parity][q].size(); ++c)
              {
                if(A[parity][q][c].size() != B[parity][q][c].size())
                  {
                    d.same_shape = false;
                    return d;
                  }
                for(size_t r = 0; r < A[parity][q][c].size(); ++r)
                  add_diff(A[parity][q][c][r], B[parity][q][c][r], d);
              }
          }
      }
    return d;
  }

  // double(x) loses x's exponent below ~1e-308; differences here are
  // relative to entries of order 1, so scale them up first
  double rel(const Diff &d) { return d.max_diff / std::max(d.max_abs, 1e-300); }

  struct Problem
  {
    std::vector<size_t> block_sizes, dims;
    std::vector<El::Matrix<El::BigFloat>> L, Y, B;
  };
  // two Q blocks: (dim 1, 5 points, n 4) and (dim 3, 4 points, n 7)
  Problem make_problem()
  {
    Problem P;
    P.block_sizes = {5, 4};
    P.dims = {1, 3};
    const std::vector<int> heights = {4, 4, 7, 6};
    for(size_t b = 0; b < 4; ++b)
      {
        const int n = heights[b], w = int(P.block_sizes[b / 2] * P.dims[b / 2]);
        auto X = same_matrix(n, n, true);
        El::Cholesky(El::LOWER, X);
        El::MakeTrapezoidal(El::LOWER, X);
        P.L.push_back(X);
        P.Y.push_back(same_matrix(n, n, true));
        P.B.push_back(same_matrix(n, w, false));
      }
    return P;
  }
  struct Dist_Problem
  {
    std::vector<El::DistMatrix<El::BigFloat>> L, Y, B;
  };
  Dist_Problem distribute(const Problem &P, const El::Grid &grid)
  {
    Dist_Problem D;
    for(size_t b = 0; b < P.B.size(); ++b)
      {
        auto add = [&](const El::Matrix<El::BigFloat> &from,
                       std::vector<El::DistMatrix<El::BigFloat>> &to) {
          to.emplace_back(from.Height(), from.Width(), grid);
          copy_matrix(from, to.back());
        };
        add(P.L[b], D.L);
        add(P.Y[b], D.Y);
        add(P.B[b], D.B);
      }
    return D;
  }
}

TEST_CASE("fixed-width bilinear pairings: conversions", "[fixed_width]")
{
  if(El::mpi::Rank() != 0)
    return;
  const int L = fastsolve::mpf_prec_limbs(El::gmp::Precision());
  REQUIRE(L == 13); // 768 bits in the unit tests
  for(int k = 0; k < 200; ++k)
    {
      El::BigFloat x = Test_Util::random_bigfloat();
      // exponents far from 1, both signs, and exact small values
      const int e = (k * 37) % 401 - 200;
      if(e >= 0)
        x <<= e;
      else
        x >>= -e;
      if(k % 7 == 0)
        x = El::BigFloat(k - 100);
      El::BigFloat y;
      fastsolve::to_bigfloat<13>(fastsolve::from_bigfloat<13>(x), y);
      CAPTURE(k);
      // F<13> holds the top 13 of x's up to 14 limbs: exact for 13-limb
      // values, else truncated toward zero by < 2^-(64 * 13 - 1) relative
      El::BigFloat err = El::Abs(x - y);
      El::BigFloat tolerance(El::Abs(x));
      tolerance >>= 64 * 13 - 1;
      REQUIRE(err <= tolerance);
      if(k % 7 == 0)
        REQUIRE(x == y);
      // round trip of an F value through BigFloat is exact
      const auto f = fastsolve::from_bigfloat<13>(y);
      El::BigFloat z;
      fastsolve::to_bigfloat<13>(f, z);
      REQUIRE(z == y);
    }
  El::BigFloat zero(0), y(1);
  fastsolve::to_bigfloat<13>(fastsolve::from_bigfloat<13>(zero), y);
  REQUIRE(y == zero);
  REQUIRE(fastsolve::from_bigfloat<13>(zero).iszero());
}

TEST_CASE("fixed-width bilinear pairings against El's", "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const auto P = make_problem();
  const int L = Fixed_Width_Bilinear::limbs(0);
  REQUIRE(L == 13);

  // reference: the fixed-width pairings on one rank (every rank its own
  // copy), at L and at L + 2 limbs
  El::Grid self_grid(El::mpi::COMM_SELF);
  const auto D1 = distribute(P, self_grid);
  Pairings F1_X, F1_Y, H1_X, H1_Y, E1_X, E1_Y;
  Fixed_Width_Bilinear::compute(P.block_sizes, P.dims, D1.L, D1.Y, D1.B, L,
                                F1_X, F1_Y, nullptr);
  Fixed_Width_Bilinear::compute(P.block_sizes, P.dims, D1.L, D1.Y, D1.B,
                                L + 2, H1_X, H1_Y, nullptr);
  el_pairings(P.block_sizes, P.dims, D1.L, D1.Y, D1.B, E1_X, E1_Y);

  SECTION("values and layout as El's, at least as accurate")
  {
    for(auto [F, E, H, name] :
        {std::make_tuple(&F1_X, &E1_X, &H1_X, "A_X_inv"),
         std::make_tuple(&F1_Y, &E1_Y, &H1_Y, "A_Y")})
      {
        CAPTURE(name);
        const auto fe = compare(*F, *E), fh = compare(*F, *H),
                   eh = compare(*E, *H);
        REQUIRE(fe.same_shape);
        REQUIRE(fe.max_abs > 0.1);
        // El at 768 bits: entries agree far below double precision
        REQUIRE(rel(fe) < 1e-200);
        // fixed width no less accurate than El (H as the reference; both
        // are rounded to 768-bit BigFloats, so allow El's error + one ulp)
        REQUIRE(fh.max_diff <= 2 * eh.max_diff + 1e-225 * fh.max_abs);
      }
  }

  SECTION("bitwise the same on every grid")
  {
    for(int height : {1, size, El::Grid::DefaultHeight(size)})
      for(int limbs : {L, 6})
        {
          CAPTURE(height);
          CAPTURE(limbs);
          El::Grid grid(El::mpi::COMM_WORLD, height);
          const auto D = distribute(P, grid);
          Pairings G_X, G_Y, R_X, R_Y;
          Fixed_Width_Bilinear::compute(P.block_sizes, P.dims, D.L, D.Y, D.B,
                                        limbs, G_X, G_Y, nullptr);
          // twice: the second call takes the bases from the cache
          Fixed_Width_Bilinear::compute(P.block_sizes, P.dims, D.L, D.Y, D.B,
                                        limbs, R_X, R_Y, nullptr);
          const Pairings *S_X = &F1_X, *S_Y = &F1_Y;
          Pairings S6_X, S6_Y;
          if(limbs != L)
            {
              Fixed_Width_Bilinear::compute(P.block_sizes, P.dims, D1.L,
                                            D1.Y, D1.B, limbs, S6_X, S6_Y,
                                            nullptr);
              S_X = &S6_X;
              S_Y = &S6_Y;
            }
          Pairings EG_X, EG_Y;
          el_pairings(P.block_sizes, P.dims, D.L, D.Y, D.B, EG_X, EG_Y);
          using Pair = std::pair<const Pairings *, const Pairings *>;
          for(auto [A, B] : {Pair(&G_X, S_X), Pair(&G_Y, S_Y),
                             Pair(&R_X, &G_X), Pair(&R_Y, &G_Y)})
            {
              const auto d = compare(*A, *B);
              REQUIRE(d.same_shape);
              REQUIRE(d.bitwise);
            }
          // and the same layout as El's on this grid
          for(const Pairings *A : {&G_X, &G_Y})
            {
              const auto d = compare(*A, A == &G_X ? EG_X : EG_Y);
              REQUIRE(d.same_shape);
              REQUIRE(rel(d) < (limbs == L ? 1e-200 : 1e-100));
            }
        }
  }
}

// Fixed_Width_Solve::x_inv_ab_minus_c (fixed_width_search_direction)
// against El's Gemm, subtraction, two Trsm and symmetrization, and bit for
// bit the same on every grid shape.
#include "sdp_solve/SDP_Solver/run/step/compute_search_direction/fixed_width_solve.hxx"

namespace
{
  // sign * Symmetrize(X^{-1} (A B - C)) by El's operations
  void el_solve(const El::DistMatrix<El::BigFloat> &L,
                const El::DistMatrix<El::BigFloat> &A,
                const El::DistMatrix<El::BigFloat> &B,
                const El::DistMatrix<El::BigFloat> &C, const int sign,
                El::DistMatrix<El::BigFloat> &out)
  {
    El::Gemm(El::NORMAL, El::NORMAL, El::BigFloat(1), A, B, El::BigFloat(0),
             out);
    out -= C;
    El::Trsm(El::LEFT, El::LOWER, El::NORMAL, El::NON_UNIT, El::BigFloat(1),
             L, out, false, El::TRSM_LARGE);
    El::Trsm(El::LEFT, El::LOWER, El::ADJOINT, El::NON_UNIT, El::BigFloat(1),
             L, out, false, El::TRSM_LARGE);
    out *= 0.5;
    El::DistMatrix<El::BigFloat> transpose(out.Grid());
    El::Transpose(out, transpose, false);
    out += transpose;
    if(sign < 0)
      out *= El::BigFloat(-1);
  }
  struct Solve_Problem
  {
    std::vector<El::Matrix<El::BigFloat>> L, A, B, C;
  };
  Solve_Problem make_solve_problem()
  {
    Solve_Problem P;
    for(int n : {5, 9, 1, 12})
      {
        auto X = same_matrix(n, n, true);
        El::Cholesky(El::LOWER, X);
        El::MakeTrapezoidal(El::LOWER, X);
        P.L.push_back(X);
        P.A.push_back(same_matrix(n, n, false));
        P.B.push_back(same_matrix(n, n, true));
        P.C.push_back(same_matrix(n, n, false));
      }
    return P;
  }
  std::vector<El::DistMatrix<El::BigFloat>>
  dist(const std::vector<El::Matrix<El::BigFloat>> &M, const El::Grid &grid)
  {
    std::vector<El::DistMatrix<El::BigFloat>> D;
    for(auto &m : M)
      {
        D.emplace_back(m.Height(), m.Width(), grid);
        copy_matrix(m, D.back());
      }
    return D;
  }
  void diff_blocks(const std::vector<El::DistMatrix<El::BigFloat>> &A,
                   const std::vector<El::DistMatrix<El::BigFloat>> &B, Diff &d)
  {
    for(size_t b = 0; b < A.size(); ++b)
      add_diff(A[b], B[b], d);
  }
}

TEST_CASE("fixed-width search-direction solve against El's", "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const auto P = make_solve_problem();
  const int L = Fixed_Width_Bilinear::limbs(0);
  El::Grid self_grid(El::mpi::COMM_SELF);
  for(int sign : {1, -1})
    {
      CAPTURE(sign);
      const auto L1 = dist(P.L, self_grid), A1 = dist(P.A, self_grid),
                 B1 = dist(P.B, self_grid), C1 = dist(P.C, self_grid);
      auto F1 = dist(P.C, self_grid), H1 = F1, E1 = F1;
      Fixed_Width_Solve::x_inv_ab_minus_c(L1, A1, B1, C1, sign, L, F1,
                                          nullptr);
      Fixed_Width_Solve::x_inv_ab_minus_c(L1, A1, B1, C1, sign, L + 2, H1,
                                          nullptr);
      for(size_t b = 0; b < E1.size(); ++b)
        el_solve(L1[b], A1[b], B1[b], C1[b], sign, E1[b]);
      Diff fe, fh, eh;
      diff_blocks(F1, E1, fe);
      diff_blocks(F1, H1, fh);
      diff_blocks(E1, H1, eh);
      REQUIRE(fe.same_shape);
      REQUIRE(fe.max_abs > 1e-3);
      REQUIRE(rel(fe) < 1e-200);
      REQUIRE(fh.max_diff <= 2 * eh.max_diff + 1e-225 * fh.max_abs);
      for(int height : {1, size, El::Grid::DefaultHeight(size)})
        {
          CAPTURE(height);
          El::Grid grid(El::mpi::COMM_WORLD, height);
          const auto LG = dist(P.L, grid), AG = dist(P.A, grid),
                     BG = dist(P.B, grid), CG = dist(P.C, grid);
          auto G = dist(P.C, grid), R = G;
          Fixed_Width_Solve::x_inv_ab_minus_c(LG, AG, BG, CG, sign, L, G,
                                              nullptr);
          // twice: the second call takes L and B from the cache
          Fixed_Width_Solve::x_inv_ab_minus_c(LG, AG, BG, CG, sign, L, R,
                                              nullptr);
          Diff g1, gr;
          diff_blocks(G, F1, g1);
          diff_blocks(R, G, gr);
          REQUIRE(g1.same_shape);
          REQUIRE(g1.bitwise);
          REQUIRE(gr.bitwise);
        }
    }
}

// The fixed-width gather (each rank converts its own
// entries, the grid all-gathers the limbs) against El's [STAR,STAR] copy and
// convert, bit for bit, on every grid shape, with shifted alignments and both
// layouts; and cached_data's two layouts of one
// matrix (the second transposed from the first) against fresh gathers.
TEST_CASE("fixed-width gather: same bits as El's [STAR,STAR] copy",
          "[fixed_width]")
{
  constexpr int L = 13;
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  auto same = [](const std::vector<fastsolve::F<L>> &a,
                 const std::vector<fastsolve::F<L>> &b) {
    if(a.size() != b.size())
      return false;
    for(size_t k = 0; k < a.size(); ++k)
      {
        if(a[k].e != b[k].e || a[k].s != b[k].s)
          return false;
        for(int i = 0; i < L; ++i)
          if(a[k].m[i] != b[k].m[i])
            return false;
      }
    return true;
  };
  for(int height : {1, size, El::Grid::DefaultHeight(size)})
    {
      El::Grid grid(El::mpi::COMM_WORLD, height);
      for(auto [h, w] : {std::pair{1, 1}, {7, 7}, {33, 20}, {5, 64}, {64, 3}})
        for(int align = 0; align < 2; ++align)
          {
            El::Matrix<El::BigFloat> M(h, w);
            if(El::mpi::Rank() == 0)
              M = Test_Util::random_matrix(h, w);
            // some zeros and exact small values among the entries
            if(El::mpi::Rank() == 0)
              for(int k = 0; k < h * w; k += 5)
                M(k % h, k / h) = El::BigFloat(k % 3 == 0 ? 0 : k - 40);
            El::mpi::Broadcast(M.Buffer(), h * w, 0, El::mpi::COMM_WORLD);
            El::DistMatrix<El::BigFloat> A(grid);
            A.Align(align % grid.Height(), align % grid.Width());
            A.Resize(h, w);
            for(El::Int lj = 0; lj < A.LocalWidth(); ++lj)
              for(El::Int li = 0; li < A.LocalHeight(); ++li)
                A.Matrix()(li, lj) = M(A.GlobalRow(li), A.GlobalCol(lj));
            for(const bool row_major : {true, false})
              {
                CAPTURE(size, height, h, w, align, row_major);
                std::vector<fastsolve::F<L>> a, b, c;
                fastsolve::dist::gather_convert<L>(A, a, row_major);
                fastsolve::dist::gather_convert_el<L>(A, b, row_major);
                fastsolve::dist::convert<L>(M, c, row_major);
                REQUIRE(same(a, b));
                REQUIRE(same(a, c));
              }
            // cached_data: the second layout from the first, then fresh
            {
              CAPTURE(size, height, h, w, align);
              fastsolve::dist::solve_cache<L>().clear();
              std::vector<fastsolve::F<L>> own_r, own_c, r, c;
              const auto cr = fastsolve::dist::cached_data<L>(A, own_r, true);
              const auto cc = fastsolve::dist::cached_data<L>(A, own_c, false);
              fastsolve::dist::convert<L>(M, r, true);
              fastsolve::dist::convert<L>(M, c, false);
              REQUIRE(same(cr, r));
              REQUIRE(same(cc, c));
              // the entries change: both layouts are gathered again
              if(A.LocalHeight() > 0 && A.LocalWidth() > 0)
                A.Matrix()(0, 0) += El::BigFloat(1);
              El::DistMatrix<El::BigFloat, El::STAR, El::STAR> As(A);
              std::vector<fastsolve::F<L>> r2, c2;
              fastsolve::dist::convert<L>(As.LockedMatrix(), r2, true);
              fastsolve::dist::convert<L>(As.LockedMatrix(), c2, false);
              const auto cc2 = fastsolve::dist::cached_data<L>(A, own_c, false);
              const auto cr2 = fastsolve::dist::cached_data<L>(A, own_r, true);
              REQUIRE(same(cc2, c2));
              REQUIRE(same(cr2, r2));
              fastsolve::dist::solve_cache<L>().clear();
            }
          }
    }
}
