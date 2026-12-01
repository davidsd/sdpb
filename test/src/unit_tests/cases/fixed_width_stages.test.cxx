#include "catch2/catch_amalgamated.hpp"

#include "sdp_solve/SDP_Solver/run/compute_bilinear_pairings/fixed_width.hxx"
#include "sdp_solve/SDP_Solver/run/fixed_width_stages.hxx"
#include "sdp_solve/Block_Matrix/Abstract_Block_Diagonal_Matrix.hxx"
#include "sdpb_util/copy_matrix.hxx"
#include "unit_tests/util/util.hxx"

#include <El.hpp>

#include <algorithm>
#include <vector>

// The later fixed-width stages against El's code
// (copied below from compute_schur_RHS, constraint_matrix_weighted_sum,
// compute_schur_complement and scale_multiply_add's Gemm), at 768 bits:
//  - El's values and layout, to 1e-200 relative;
//  - at least as accurate as El, against the same kernel at two more limbs;
//  - bit for bit the same on every grid shape (and from the caches).

namespace
{
  using Blocks = std::vector<El::DistMatrix<El::BigFloat>>;
  using Pairings = Fixed_Width_Bilinear::Pairings;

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
  Blocks dist(const std::vector<El::Matrix<El::BigFloat>> &M,
              const El::Grid &grid)
  {
    Blocks D;
    for(auto &m : M)
      {
        D.emplace_back(m.Height(), m.Width(), grid);
        copy_matrix(m, D.back());
      }
    return D;
  }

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
  Diff diff(const Blocks &A, const Blocks &B)
  {
    Diff d;
    if(A.size() != B.size())
      d.same_shape = false;
    else
      for(size_t b = 0; b < A.size(); ++b)
        add_diff(A[b], B[b], d);
    return d;
  }
  double rel(const Diff &d)
  {
    return d.max_diff / std::max(d.max_abs, 1e-300);
  }
  // F (L limbs) against El (E) and the L + 2 kernel (H)
  void check_accuracy(const Blocks &F, const Blocks &E, const Blocks &H)
  {
    const auto fe = diff(F, E), fh = diff(F, H), eh = diff(E, H);
    REQUIRE(fe.same_shape);
    REQUIRE(fe.max_abs > 1e-3);
    REQUIRE(rel(fe) < 1e-200);
    REQUIRE(fh.max_diff <= 2 * eh.max_diff + 1e-225 * fh.max_abs);
  }

  // Two blocks: (5 points, dim 1; bases 4 x 5 and 4 x 5) and (4 points,
  // dim 3; bases 7 x 4 and 6 x 4)
  const std::vector<size_t> num_points = {5, 4}, dims = {1, 3};
  const std::vector<int> heights = {4, 4, 7, 6};

  // constraint_matrix_weighted_sum, then + sign C
  void el_weighted_sum(const Blocks &bases, const Blocks &a, const Blocks *C,
                       const int sign, Blocks &result)
  {
    for(size_t bi = 0; bi < num_points.size(); ++bi)
      {
        const size_t block_size = num_points[bi];
        for(size_t parity = 0; parity < 2; ++parity)
          {
            auto &result_block = result[2 * bi + parity];
            const auto &bilinear_bases_block = bases[2 * bi + parity];
            El::Zero(result_block);
            for(size_t column_block = 0; column_block < dims[bi];
                ++column_block)
              for(size_t row_block = 0; row_block <= column_block;
                  ++row_block)
                {
                  const size_t result_block_size(
                    bilinear_bases_block.Height());
                  const size_t column_offset(column_block * result_block_size),
                    row_offset(row_block * result_block_size);
                  size_t vector_offset(
                    ((column_block * (column_block + 1)) / 2 + row_block)
                    * block_size);
                  El::DistMatrix<El::BigFloat> sub_vector(El::LockedView(
                    a[bi], vector_offset, 0, block_size, 1));
                  El::DistMatrix<El::BigFloat> scaled_bases(
                    bilinear_bases_block);
                  El::DiagonalScale(El::LeftOrRight::RIGHT,
                                    El::Orientation::NORMAL, sub_vector,
                                    scaled_bases);
                  El::DistMatrix<El::BigFloat> result_sub_block(
                    El::View(result_block, row_offset, column_offset,
                             result_block_size, result_block_size));
                  El::Gemm(El::Orientation::NORMAL, El::Orientation::TRANSPOSE,
                           El::BigFloat(column_block == row_block ? 1 : 0.5),
                           bilinear_bases_block, scaled_bases,
                           El::BigFloat(0), result_sub_block);
                }
            if(dims[bi] > 1)
              El::MakeSymmetric(El::UpperOrLowerNS::UPPER, result_block);
            if(C != nullptr)
              El::Axpy(El::BigFloat(sign), (*C)[2 * bi + parity],
                       result_block);
          }
      }
  }

  // compute_schur_RHS
  void el_schur_rhs(const Blocks &bases, const Blocks &dual_residues,
                    const Blocks &Z, Blocks &dx)
  {
    for(size_t bi = 0; bi < num_points.size(); ++bi)
      {
        auto &dx_block = dx[bi];
        dx_block = dual_residues[bi];
        dx_block *= -1;
        const size_t dx_block_size(num_points[bi]);
        for(size_t parity = 0; parity < 2; ++parity)
          {
            const auto &Z_block = Z[2 * bi + parity];
            const auto &bilinear_bases_block = bases[2 * bi + parity];
            const size_t Z_block_size(bilinear_bases_block.Height());
            El::DistMatrix<El::BigFloat> ones(Z_block.Grid());
            El::Ones(ones, Z_block_size, 1);
            for(size_t column_block = 0; column_block < dims[bi];
                ++column_block)
              for(size_t row_block = 0; row_block <= column_block;
                  ++row_block)
                {
                  size_t column_offset(column_block * Z_block_size),
                    row_offset(row_block * Z_block_size);
                  El::DistMatrix<El::BigFloat> Z_sub_block(
                    El::LockedView(Z_block, row_offset, column_offset,
                                   Z_block_size, Z_block_size)),
                    Z_times_q(Z_block_size, dx_block_size, Z_block.Grid());
                  El::Zero(Z_times_q);
                  El::DistMatrix<El::BigFloat> q_Z_q(Z_times_q);
                  El::Zero(q_Z_q);
                  El::Gemm(El::Orientation::NORMAL, El::Orientation::NORMAL,
                           El::BigFloat(1), Z_sub_block, bilinear_bases_block,
                           El::BigFloat(0), Z_times_q);
                  El::Hadamard(Z_times_q, bilinear_bases_block, q_Z_q);
                  const size_t dx_row_offset(
                    ((column_block * (column_block + 1)) / 2 + row_block)
                    * dx_block_size);
                  El::DistMatrix<El::BigFloat> dx_sub_block(
                    El::View(dx_block, dx_row_offset, 0, dx_block_size, 1));
                  El::Gemv(El::Orientation::TRANSPOSE, El::BigFloat(-1),
                           q_Z_q, ones, El::BigFloat(1), dx_sub_block);
                }
          }
      }
  }

  // compute_schur_complement (block sizes num_points, dims)
  void el_schur_complement(const Pairings &A_X_inv, const Pairings &A_Y,
                           Blocks &schur)
  {
    El::BigFloat element, product;
    for(size_t Q_index = 0; Q_index < num_points.size(); ++Q_index)
      {
        const size_t block_size(num_points[Q_index]), dim(dims[Q_index]);
        auto &schur_complement_block = schur[Q_index];
        El::DistMatrix<El::BigFloat> temp(block_size, block_size,
                                          schur_complement_block.Grid()),
          temp_result(temp);
        for(size_t column_block_0 = 0; column_block_0 < dim; ++column_block_0)
          for(size_t row_block_0 = 0; row_block_0 <= column_block_0;
              ++row_block_0)
            {
              size_t result_row_offset(
                ((column_block_0 * (column_block_0 + 1)) / 2 + row_block_0)
                * block_size);
              for(size_t column_block_1 = 0; column_block_1 < dim;
                  ++column_block_1)
                for(size_t row_block_1 = 0; row_block_1 <= column_block_1;
                    ++row_block_1)
                  {
                    for(int64_t row(0); row < temp_result.LocalHeight(); ++row)
                      for(int64_t column(0); column < temp_result.LocalWidth();
                          ++column)
                        {
                          element.Zero();
                          for(size_t parity(0); parity < 2; ++parity)
                            {
                              const auto &X = A_X_inv[parity][Q_index];
                              const auto &Y = A_Y[parity][Q_index];
                              product = X[column_block_0][row_block_1]
                                          .GetLocalCRef(row, column);
                              product *= Y[column_block_1][row_block_0]
                                           .GetLocalCRef(row, column);
                              element += product;
                              product = X[row_block_0][row_block_1]
                                          .GetLocalCRef(row, column);
                              product *= Y[column_block_1][column_block_0]
                                           .GetLocalCRef(row, column);
                              element += product;
                              product = X[column_block_0][column_block_1]
                                          .GetLocalCRef(row, column);
                              product *= Y[row_block_1][row_block_0]
                                           .GetLocalCRef(row, column);
                              element += product;
                              product = X[row_block_0][column_block_1]
                                          .GetLocalCRef(row, column);
                              product *= Y[row_block_1][column_block_0]
                                           .GetLocalCRef(row, column);
                              element += product;
                            }
                          element /= 4;
                          temp_result.SetLocal(row, column, element);
                        }
                    size_t result_column_offset(
                      ((column_block_1 * (column_block_1 + 1)) / 2
                       + row_block_1)
                      * block_size);
                    El::DistMatrix<El::BigFloat> result_submatrix(El::View(
                      schur_complement_block, result_row_offset,
                      result_column_offset, block_size, block_size));
                    El::Copy(temp_result, result_submatrix);
                  }
            }
        El::MakeSymmetric(El::UpperOrLower::LOWER, schur_complement_block);
      }
  }

  struct Stage_Problem
  {
    // bases m x N; a, d: vectors of dim (dim + 1) / 2 N; Z, C symmetric
    std::vector<El::Matrix<El::BigFloat>> bases, a, d, Z, C;
    // for the pairings: L_X, Y (n x n), pairing bases (n x dim N)
    std::vector<El::Matrix<El::BigFloat>> L, Y, B;
  };
  Stage_Problem make_stage_problem()
  {
    Stage_Problem P;
    for(size_t bi = 0; bi < num_points.size(); ++bi)
      {
        const int N = num_points[bi], dim = dims[bi],
                  E = dim * (dim + 1) / 2 * N;
        P.a.push_back(same_matrix(E, 1, false));
        P.d.push_back(same_matrix(E, 1, false));
        for(int parity = 0; parity < 2; ++parity)
          {
            const int m = heights[2 * bi + parity];
            P.bases.push_back(same_matrix(m, N, false));
            P.Z.push_back(same_matrix(m * dim, m * dim, true));
            P.C.push_back(same_matrix(m * dim, m * dim, true));
            const int n = m;
            auto X = same_matrix(n, n, true);
            El::Cholesky(El::LOWER, X);
            El::MakeTrapezoidal(El::LOWER, X);
            P.L.push_back(X);
            P.Y.push_back(same_matrix(n, n, true));
            P.B.push_back(same_matrix(n, dim * N, false));
          }
      }
    return P;
  }
  Blocks schur_blocks(const El::Grid &grid)
  {
    Blocks S;
    for(size_t bi = 0; bi < num_points.size(); ++bi)
      {
        const int s = dims[bi] * (dims[bi] + 1) / 2 * num_points[bi];
        S.emplace_back(s, s, grid);
        El::Zero(S.back());
      }
    return S;
  }
}

TEST_CASE("fixed-width products (XY, dX dY) against El's", "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int L = Fixed_Width_Bilinear::limbs(0);
  REQUIRE(L == 13);
  std::vector<El::Matrix<El::BigFloat>> A, B, C;
  for(int n : {5, 9, 1, 12})
    {
      A.push_back(same_matrix(n, n, false));
      B.push_back(same_matrix(n, n, true));
      C.push_back(same_matrix(n, n, false));
    }
  El::Grid self_grid(El::mpi::COMM_SELF);
  for(const bool with_C : {false, true})
    {
      CAPTURE(with_C);
      const auto A1 = dist(A, self_grid), B1 = dist(B, self_grid),
                 C1 = dist(C, self_grid);
      auto F1 = C1, H1 = C1, E1 = C1;
      const Blocks *Cp = with_C ? &C1 : nullptr;
      // C may be the output (the corrector's R): use copies as outputs
      Fixed_Width_Stages::minus_product_blocks(A1, B1, Cp, F1, L, false);
      Fixed_Width_Stages::minus_product_blocks(A1, B1, Cp, H1, L + 2, false);
      for(size_t b = 0; b < E1.size(); ++b)
        El::Gemm(El::NORMAL, El::NORMAL, El::BigFloat(-1), A1[b], B1[b],
                 El::BigFloat(with_C ? 1 : 0), E1[b]);
      check_accuracy(F1, E1, H1);
      // in place (out = C)
      if(with_C)
        {
          auto I1 = C1;
          Fixed_Width_Stages::minus_product_blocks(A1, B1, &I1, I1, L, false);
          REQUIRE(diff(I1, F1).bitwise);
        }
      for(int height : {1, size, El::Grid::DefaultHeight(size)})
        {
          CAPTURE(height);
          El::Grid grid(El::mpi::COMM_WORLD, height);
          const auto AG = dist(A, grid), BG = dist(B, grid),
                     CG = dist(C, grid);
          auto G = CG, R = CG;
          const Blocks *CGp = with_C ? &CG : nullptr;
          Fixed_Width_Stages::minus_product_blocks(AG, BG, CGp, G, L, true);
          // twice: B from the cache
          Fixed_Width_Stages::minus_product_blocks(AG, BG, CGp, R, L, true);
          const auto g1 = diff(G, F1);
          REQUIRE(g1.same_shape);
          REQUIRE(g1.bitwise);
          REQUIRE(diff(R, G).bitwise);
        }
    }
}

TEST_CASE("fixed-width constraint sums against El's", "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int L = Fixed_Width_Bilinear::limbs(0);
  const auto P = make_stage_problem();
  El::Grid self_grid(El::mpi::COMM_SELF);
  const auto bases1 = dist(P.bases, self_grid), a1 = dist(P.a, self_grid),
             d1 = dist(P.d, self_grid), Z1 = dist(P.Z, self_grid),
             C1 = dist(P.C, self_grid);

  SECTION("sum_p A_p a_p (+ sign C)")
  {
    for(const int sign : {0, 1, -1})
      {
        CAPTURE(sign);
        const Blocks *Cp = sign != 0 ? &C1 : nullptr;
        auto F1 = Z1, H1 = Z1, E1 = Z1;
        Fixed_Width_Stages::weighted_sum_blocks(num_points, dims, bases1, a1,
                                                Cp, sign, F1, L);
        Fixed_Width_Stages::weighted_sum_blocks(num_points, dims, bases1, a1,
                                                Cp, sign, H1, L + 2);
        el_weighted_sum(bases1, a1, Cp, sign, E1);
        check_accuracy(F1, E1, H1);
        for(int height : {1, size, El::Grid::DefaultHeight(size)})
          {
            CAPTURE(height);
            El::Grid grid(El::mpi::COMM_WORLD, height);
            const auto basesG = dist(P.bases, grid), aG = dist(P.a, grid),
                       CG = dist(P.C, grid);
            auto G = dist(P.Z, grid), R = G;
            const Blocks *CGp = sign != 0 ? &CG : nullptr;
            Fixed_Width_Stages::weighted_sum_blocks(num_points, dims, basesG,
                                                    aG, CGp, sign, G, L);
            Fixed_Width_Stages::weighted_sum_blocks(num_points, dims, basesG,
                                                    aG, CGp, sign, R, L);
            const auto g1 = diff(G, F1);
            REQUIRE(g1.same_shape);
            REQUIRE(g1.bitwise);
            REQUIRE(diff(R, G).bitwise);
          }
      }
  }

  SECTION("Schur RHS -dual_residues - Tr(A_p Z)")
  {
    auto F1 = d1, H1 = d1, E1 = d1;
    Fixed_Width_Stages::schur_rhs_blocks(num_points, dims, bases1, d1, Z1, F1,
                                         L);
    Fixed_Width_Stages::schur_rhs_blocks(num_points, dims, bases1, d1, Z1, H1,
                                         L + 2);
    el_schur_rhs(bases1, d1, Z1, E1);
    check_accuracy(F1, E1, H1);
    for(int height : {1, size, El::Grid::DefaultHeight(size)})
      {
        CAPTURE(height);
        El::Grid grid(El::mpi::COMM_WORLD, height);
        const auto basesG = dist(P.bases, grid), dG = dist(P.d, grid),
                   ZG = dist(P.Z, grid);
        auto G = dG, R = dG;
        Fixed_Width_Stages::schur_rhs_blocks(num_points, dims, basesG, dG, ZG,
                                             G, L);
        Fixed_Width_Stages::schur_rhs_blocks(num_points, dims, basesG, dG, ZG,
                                             R, L);
        const auto g1 = diff(G, F1);
        REQUIRE(g1.same_shape);
        REQUIRE(g1.bitwise);
        REQUIRE(diff(R, G).bitwise);
      }
  }
}

TEST_CASE("fixed-width Schur complement against El's", "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int L = Fixed_Width_Bilinear::limbs(0);
  const auto P = make_stage_problem();
  auto &stage = Fixed_Width_Bilinear::stage_limbs();
  const auto saved = stage;
  // the pairings and the Schur complement at `limbs`, from the kept
  // triangles; El's Schur complement from the same (BigFloat) pairings
  auto run = [&](const El::Grid &grid, const int limbs, Blocks &S,
                 Blocks *E) {
    const auto Ld = dist(P.L, grid), Yd = dist(P.Y, grid),
               Bd = dist(P.B, grid);
    Pairings A_X, A_Y;
    stage.schur = limbs;
    Fixed_Width_Bilinear::compute(num_points, dims, Ld, Yd, Bd, limbs, A_X,
                                  A_Y, nullptr);
    S = schur_blocks(grid);
    const bool used
      = Fixed_Width_Bilinear::schur_complement(A_X, A_Y, S, nullptr);
    REQUIRE(used);
    if(E != nullptr)
      {
        // With the triangles kept, compute() writes each
        // sub-block as its diagonal. El's Schur complement needs the whole
        // sub-blocks: compute() writes those when the Schur stage is off,
        // from the same triangles. Their diagonals must be the diagonal
        // form's, bit for bit (one verdict on every rank: no REQUIRE may
        // fail on some ranks only before a collective).
        Pairings A_X_full, A_Y_full;
        stage.schur = 0;
        Fixed_Width_Bilinear::compute(num_points, dims, Ld, Yd, Bd, limbs,
                                      A_X_full, A_Y_full, nullptr);
        stage.schur = limbs;
        int same = Fixed_Width_Bilinear::whole_sub_blocks(A_X_full)
                   && Fixed_Width_Bilinear::whole_sub_blocks(A_Y_full);
        int diagonal_form = 1;
        const std::pair<const Pairings *, const Pairings *> pairs[]
          = {{&A_X, &A_X_full}, {&A_Y, &A_Y_full}};
        for(const auto &pair : pairs)
          for(size_t parity = 0; parity < 2; ++parity)
            for(size_t q = 0; q < (*pair.first)[parity].size(); ++q)
              for(size_t cb = 0; cb < (*pair.first)[parity][q].size(); ++cb)
                for(size_t rb = 0; rb < (*pair.first)[parity][q][cb].size();
                    ++rb)
                  {
                    const auto &D = (*pair.first)[parity][q][cb][rb];
                    const auto &M = (*pair.second)[parity][q][cb][rb];
                    if(M.Height() > 1)
                      diagonal_form = diagonal_form && D.Width() == 1;
                    const auto d = Fixed_Width_Bilinear::sub_block_diagonal(D);
                    const auto m = Fixed_Width_Bilinear::sub_block_diagonal(M);
                    same = same && d.Height() == m.Height()
                           && d.LocalHeight() == m.LocalHeight()
                           && d.LocalWidth() == m.LocalWidth();
                    // (a column is local only to its grid column's ranks)
                    for(El::Int i = 0; same && d.LocalWidth() > 0
                                       && i < d.LocalHeight();
                        ++i)
                      {
                        const auto a = d.GetLocalCRef(i, 0).gmp_float.get_mpf_t();
                        const auto b = m.GetLocalCRef(i, 0).gmp_float.get_mpf_t();
                        same = a->_mp_size == b->_mp_size
                               && (a->_mp_size == 0 || a->_mp_exp == b->_mp_exp)
                               && std::equal(a->_mp_d,
                                             a->_mp_d + std::abs(a->_mp_size),
                                             b->_mp_d);
                      }
                  }
        same = El::mpi::AllReduce(same, El::mpi::MIN, El::mpi::COMM_WORLD);
        diagonal_form = El::mpi::AllReduce(diagonal_form, El::mpi::MIN,
                                           El::mpi::COMM_WORLD);
        REQUIRE(diagonal_form);
        REQUIRE(same);
        *E = schur_blocks(grid);
        el_schur_complement(A_X_full, A_Y_full, *E);
      }
    // nothing kept any more: a second call declines
    Blocks again = schur_blocks(grid);
    REQUIRE(!Fixed_Width_Bilinear::schur_complement(A_X, A_Y, again, nullptr));
    // changed pairings: declined
    Fixed_Width_Bilinear::compute(num_points, dims, Ld, Yd, Bd, limbs, A_X,
                                  A_Y, nullptr);
    if(A_X[1][1][2][0].LocalHeight() > 0 && A_X[1][1][2][0].LocalWidth() > 0)
      A_X[1][1][2][0].Matrix()(0, 0) *= El::BigFloat(2);
    REQUIRE(!Fixed_Width_Bilinear::schur_complement(A_X, A_Y, again, nullptr));
  };
  El::Grid self_grid(El::mpi::COMM_SELF);
  Blocks F1, H1, E1, unused;
  run(self_grid, L, F1, &E1);
  run(self_grid, L + 2, H1, nullptr);
  // H's pairings differ from F's at the L-limb level; compare against El
  // on F's pairings (values) and against H only through the Schur
  // complement's own rounding: F within El's error of H plus the pairings'
  {
    const auto fe = diff(F1, E1);
    REQUIRE(fe.same_shape);
    REQUIRE(fe.max_abs > 1e-3);
    REQUIRE(rel(fe) < 1e-200);
  }
  for(int height : {1, size, El::Grid::DefaultHeight(size)})
    {
      CAPTURE(height);
      El::Grid grid(El::mpi::COMM_WORLD, height);
      Blocks G, EG;
      run(grid, L, G, &EG);
      const auto g1 = diff(G, F1);
      REQUIRE(g1.same_shape);
      REQUIRE(g1.bitwise);
      const auto ge = diff(G, EG);
      REQUIRE(ge.same_shape);
      REQUIRE(rel(ge) < 1e-200);
    }
  stage = saved;
}

TEST_CASE("fixed-width Cholesky against El's", "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int L = Fixed_Width_Bilinear::limbs(0);
  std::vector<El::Matrix<El::BigFloat>> A;
  for(int n : {5, 9, 1, 12, 30})
    A.push_back(same_matrix(n, n, true));
  El::Grid self_grid(El::mpi::COMM_SELF);
  const auto A1 = dist(A, self_grid);
  auto F1 = A1, H1 = A1, E1 = A1;
  for(size_t b = 0; b < A1.size(); ++b)
    {
      Fixed_Width_Stages::cholesky_block(F1[b], L);
      Fixed_Width_Stages::cholesky_block(H1[b], L + 2);
      El::Cholesky(El::LOWER, E1[b]);
    }
  // the upper triangles are A's in all three, so they don't move the check
  check_accuracy(F1, E1, H1);
  for(int height : {1, size, El::Grid::DefaultHeight(size)})
    {
      CAPTURE(height);
      El::Grid grid(El::mpi::COMM_WORLD, height);
      auto G = dist(A, grid);
      for(auto &M : G)
        Fixed_Width_Stages::cholesky_block(M, L);
      const auto g1 = diff(G, F1);
      REQUIRE(g1.same_shape);
      REQUIRE(g1.bitwise);
    }
  // not positive definite: throws
  El::Matrix<El::BigFloat> N(2, 2);
  N(0, 0) = 1;
  N(1, 0) = 2;
  N(0, 1) = 2;
  N(1, 1) = 1;
  auto ND = dist({N}, self_grid);
  REQUIRE_THROWS(Fixed_Width_Stages::cholesky_block(ND[0], L));
}

// The step length's congruence L^-1 A L^-T at fixed width, against
// El's two Trsm (lower_triangular_inverse_congruence) at the working
// precision and against itself at two more limbs; and the same bits on every
// grid shape.
TEST_CASE("fixed-width step-length congruence against El's", "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int L = Fixed_Width_Bilinear::limbs(0);
  std::vector<El::Matrix<El::BigFloat>> Lm, A;
  for(int n : {5, 9, 1, 12, 30})
    {
      // L: the lower triangle of an SPD matrix's Cholesky factor (its upper
      // triangle keeps the matrix's entries, as the solver's factors do)
      auto S = same_matrix(n, n, true);
      El::Cholesky(El::LOWER, S);
      Lm.push_back(S);
      // A symmetric, both triangles stored (dX, dY)
      const auto G = same_matrix(n, n, false);
      El::Matrix<El::BigFloat> M(n, n);
      for(int j = 0; j < n; ++j)
        for(int i = 0; i < n; ++i)
          M(i, j) = G.CRef(i, j) + G.CRef(j, i);
      A.push_back(M);
    }
  El::Grid self_grid(El::mpi::COMM_SELF);
  const auto L1 = dist(Lm, self_grid);
  auto F1 = dist(A, self_grid), H1 = F1, E1 = F1;
  for(size_t b = 0; b < F1.size(); ++b)
    {
      Fixed_Width_Stages::congruence_block(L1[b], F1[b], L);
      Fixed_Width_Stages::congruence_block(L1[b], H1[b], L + 2);
      lower_triangular_inverse_congruence(L1[b], E1[b]);
    }
  check_accuracy(F1, E1, H1);
  for(int height : {1, size, El::Grid::DefaultHeight(size)})
    {
      CAPTURE(height);
      El::Grid grid(El::mpi::COMM_WORLD, height);
      const auto LG = dist(Lm, grid);
      auto G = dist(A, grid);
      for(size_t b = 0; b < G.size(); ++b)
        Fixed_Width_Stages::congruence_block(LG[b], G[b], L);
      const auto g1 = diff(G, F1);
      REQUIRE(g1.same_shape);
      REQUIRE(g1.bitwise);
    }
}

// fixed_width_cholesky's fallback to stock GMP (El) Cholesky.
//  - 2 x 2 SPD control A = [[1, 1], [1, 1 + 2^-384]]: six
//    limbs (384 bits) lose the last bit of A_11, so the fixed-width pivot is
//    0 and the stage throws without the fallback; with it the block is
//    factored by El at the working precision (768 bits here) and L_11 is
//    2^-192 exactly, El's own result bit for bit;
//  - a truly indefinite matrix still throws, as El does;
//  - rank consistency: on a grid of all ranks, a failed pivot seen by one
//    rank only (test hook) sends every rank to El (the result is El's on
//    every rank, A unchanged before it), and every rank counts one fallback.
TEST_CASE("fixed-width Cholesky: stock GMP fallback", "[fixed_width]")
{
  auto &stage = Fixed_Width_Bilinear::stage_limbs();
  const auto saved = stage;
  const bool saved_fallback = Fixed_Width_Stages::cholesky_fallback();
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  El::Grid self_grid(El::mpi::COMM_SELF);
  stage.cholesky = 6;

  El::Matrix<El::BigFloat> A(2, 2);
  El::BigFloat eps = 1, l11 = 1;
  for(int k = 0; k < 384; ++k)
    eps /= 2;
  for(int k = 0; k < 192; ++k)
    l11 /= 2;
  A(0, 0) = 1;
  A(1, 0) = 1;
  A(0, 1) = 1;
  A(1, 1) = El::BigFloat(1) + eps;
  REQUIRE(A(1, 1) != El::BigFloat(1));

  SECTION("2 x 2 SPD control, one rank")
  {
    auto plain = dist({A}, self_grid);
    REQUIRE(Fixed_Width_Stages::cholesky_pivot(plain[0], 6) == 1);
    // A unchanged by the failed attempt
    REQUIRE(plain[0].GetLocal(1, 1) == A(1, 1));
    REQUIRE_THROWS(Fixed_Width_Stages::cholesky_block(plain[0], 6));
    // seven limbs keep the bit (control)
    auto seven = dist({A}, self_grid);
    REQUIRE(Fixed_Width_Stages::cholesky_pivot(seven[0], 7) == -1);

    Fixed_Width_Stages::cholesky_fallback() = false;
    auto off = dist({A}, self_grid);
    REQUIRE_THROWS(Fixed_Width_Stages::cholesky(off[0], "test", 0, 0));

    Fixed_Width_Stages::cholesky_fallback() = true;
    const size_t before = Fixed_Width_Stages::cholesky_fallbacks();
    auto fb = dist({A}, self_grid), el = dist({A}, self_grid);
    REQUIRE(Fixed_Width_Stages::cholesky(fb[0], "test", 0, 0));
    El::Cholesky(El::LOWER, el[0]);
    REQUIRE(Fixed_Width_Stages::cholesky_fallbacks() == before + 1);
    REQUIRE(fb[0].GetLocal(0, 0) == El::BigFloat(1));
    REQUIRE(fb[0].GetLocal(1, 0) == El::BigFloat(1));
    REQUIRE(fb[0].GetLocal(1, 1) == l11);
    const auto d = diff(fb, el);
    REQUIRE(d.same_shape);
    REQUIRE(d.bitwise);
  }
  SECTION("truly indefinite: still throws")
  {
    El::Matrix<El::BigFloat> N(2, 2);
    N(0, 0) = 1;
    N(1, 0) = 2;
    N(0, 1) = 2;
    N(1, 1) = 1;
    auto ND = dist({N}, self_grid);
    Fixed_Width_Stages::cholesky_fallback() = true;
    REQUIRE_THROWS(Fixed_Width_Stages::cholesky(ND[0], "test", 0, 0));
    auto NE = dist({N}, self_grid);
    REQUIRE_THROWS(El::Cholesky(El::LOWER, NE[0]));
  }
  SECTION("rank consistency on a grid of all ranks")
  {
    Fixed_Width_Stages::cholesky_fallback() = true;
    for(int height : {1, size, El::Grid::DefaultHeight(size)})
      {
        CAPTURE(height);
        El::Grid grid(El::mpi::COMM_WORLD, height);
        // the 2 x 2 control: every rank's pivot fails
        {
          const size_t before = Fixed_Width_Stages::cholesky_fallbacks();
          auto G = dist({A}, grid), E = dist({A}, grid);
          REQUIRE(Fixed_Width_Stages::cholesky(G[0], "test", 0, 0));
          El::Cholesky(El::LOWER, E[0]);
          const auto d = diff(G, E);
          REQUIRE(d.bitwise);
          REQUIRE(Fixed_Width_Stages::cholesky_fallbacks() == before + 1);
        }
        // a well-conditioned SPD block with only the last rank of the grid
        // seeing a failed pivot: every rank falls back, the result is El's
        const auto S = same_matrix(9, 9, true);
        for(int fail : {-1, size - 1})
          {
            CAPTURE(fail);
            const size_t before = Fixed_Width_Stages::cholesky_fallbacks();
            Fixed_Width_Stages::cholesky_test_fail_rank() = fail;
            auto G = dist({S}, grid), E = dist({S}, grid),
                 F = dist({S}, grid);
            REQUIRE(Fixed_Width_Stages::cholesky(G[0], "test", 0, 0));
            Fixed_Width_Stages::cholesky_test_fail_rank() = -1;
            El::Cholesky(El::LOWER, E[0]);
            Fixed_Width_Stages::cholesky_block(F[0], 6);
            const size_t took
              = Fixed_Width_Stages::cholesky_fallbacks() - before;
            REQUIRE(took == (fail < 0 ? 0 : 1));
            const auto d = diff(G, fail < 0 ? F : E);
            REQUIRE(d.same_shape);
            REQUIRE(d.bitwise);
            // the same count on every rank
            long long t = took, lo = 0, hi = 0;
            MPI_Allreduce(&t, &lo, 1, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);
            MPI_Allreduce(&t, &hi, 1, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
            REQUIRE(lo == hi);
          }
      }
  }
  Fixed_Width_Stages::cholesky_test_fail_rank() = -1;
  Fixed_Width_Stages::cholesky_fallback() = saved_fallback;
  stage = saved;
}

// The fixed-width pairings skip the bases' zero rows (bases = 1_dim
// (x) q, the sandbox's the Kronecker pairings structure): the same bits as the
// dense loops, and El's values.
TEST_CASE("fixed-width pairings on Kronecker bases: same bits as dense",
          "[fixed_width]")
{
  const int size = El::mpi::Size(El::mpi::COMM_WORLD);
  const int L = Fixed_Width_Bilinear::limbs(0);
  // blocks (N 5, dim 1, k 4) and (N 4, dim 3, k 7 / 6)
  std::vector<El::Matrix<El::BigFloat>> Lx, Y, B;
  for(size_t bi = 0; bi < num_points.size(); ++bi)
    for(int parity = 0; parity < 2; ++parity)
      {
        const int k = heights[2 * bi + parity], dim = dims[bi],
                  N = num_points[bi], n = k * dim;
        auto X = same_matrix(n, n, true);
        El::Cholesky(El::LOWER, X);
        El::MakeTrapezoidal(El::LOWER, X);
        Lx.push_back(X);
        Y.push_back(same_matrix(n, n, true));
        const auto q = same_matrix(k, N, false);
        El::Matrix<El::BigFloat> K(n, dim * N);
        El::Zero(K);
        for(int c = 0; c < dim; ++c)
          for(int j = 0; j < N; ++j)
            for(int i = 0; i < k; ++i)
              K(c * k + i, c * N + j) = q(i, j);
        B.push_back(K);
      }
  auto &dense = Fixed_Width_Bilinear::dense_loops();
  for(int height : {1, size, El::Grid::DefaultHeight(size)})
    {
      CAPTURE(height);
      El::Grid grid(El::mpi::COMM_WORLD, height);
      const auto LG = dist(Lx, grid), YG = dist(Y, grid), BG = dist(B, grid);
      Pairings S_X, S_Y, D_X, D_Y;
      dense = false;
      Fixed_Width_Bilinear::compute(num_points, dims, LG, YG, BG, L, S_X, S_Y,
                                    nullptr);
      dense = true;
      Fixed_Width_Bilinear::compute(num_points, dims, LG, YG, BG, L, D_X, D_Y,
                                    nullptr);
      dense = false;
      for(auto [A, Bp] : {std::make_pair(&S_X, &D_X),
                          std::make_pair(&S_Y, &D_Y)})
        for(size_t parity = 0; parity < 2; ++parity)
          for(size_t Q = 0; Q < (*A)[parity].size(); ++Q)
            for(size_t c = 0; c < (*A)[parity][Q].size(); ++c)
              {
                Diff d;
                for(size_t r = 0; r < (*A)[parity][Q][c].size(); ++r)
                  add_diff((*A)[parity][Q][c][r], (*Bp)[parity][Q][c][r], d);
                REQUIRE(d.same_shape);
                REQUIRE(d.bitwise);
                REQUIRE(d.max_abs > 1e-6);
              }
    }
}
