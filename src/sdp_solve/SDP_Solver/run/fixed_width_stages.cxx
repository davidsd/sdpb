// See fixed_width_stages.hxx. The fixed-width floats
// and the accumulator are fp.hxx's; the
// dot kernel is dotu (dot_upper.hxx); gathers, the cache and the
// splits are (distributed.hxx).

#include "fixed_width_stages.hxx"
#include "compute_bilinear_pairings/fixed_width.hxx"

#include "sdpb_util/assert.hxx"
#include "sdpb_util/fixed_width/bigfloat.hxx"
#include "sdpb_util/fixed_width/dot_upper.hxx"
#include "sdpb_util/fixed_width/distributed.hxx"

#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

namespace
{
  using fastsolve::F;
  using fastsolve::dotu;
  using fastsolve::dist::all_gather_split;
  using fastsolve::dist::cached_data;
  using fastsolve::dist::gather_convert;
  using fastsolve::dist::split_begin;

  // (u, v), u >= v, of the packed lower-triangle index s = u (u + 1) / 2 + v
  inline void unpack_lower(const int64_t s, int64_t &u, int64_t &v)
  {
    u = int64_t((std::sqrt(8.0 * double(s) + 1.0) - 1.0) / 2.0);
    while(u * (u + 1) / 2 > s)
      --u;
    while((u + 1) * (u + 2) / 2 <= s)
      ++u;
    v = s - u * (u + 1) / 2;
  }

  template <int L>
  void minus_product_L(const std::vector<El::DistMatrix<El::BigFloat>> &A,
                       const std::vector<El::DistMatrix<El::BigFloat>> &B,
                       const std::vector<El::DistMatrix<El::BigFloat>> *C,
                       std::vector<El::DistMatrix<El::BigFloat>> &out,
                       const bool cache_B)
  {
    const size_t num_blocks = A.size();
    ASSERT_EQUAL(B.size(), num_blocks);
    ASSERT_EQUAL(out.size(), num_blocks);
    if(C != nullptr)
      ASSERT_EQUAL(C->size(), num_blocks);
    std::vector<F<L>> A_row, own_B;
    for(size_t b = 0; b < num_blocks; ++b)
      {
        const int n = int(A[b].Height());
        ASSERT_EQUAL(A[b].Width(), n);
        ASSERT_EQUAL(B[b].Height(), n);
        ASSERT_EQUAL(B[b].Width(), n);
        auto &M = out[b];
        ASSERT_EQUAL(M.Height(), n);
        ASSERT_EQUAL(M.Width(), n);
        if(C != nullptr)
          {
            const auto &Cb = (*C)[b];
            ASSERT(Cb.Height() == n && Cb.Width() == n
                     && Cb.LocalHeight() == M.LocalHeight()
                     && Cb.LocalWidth() == M.LocalWidth()
                     && Cb.ColAlign() == M.ColAlign()
                     && Cb.RowAlign() == M.RowAlign()
                     && &Cb.Grid() == &M.Grid(),
                   "fixedWidthProducts: C and the output differ in layout");
          }
        gather_convert<L>(A[b], A_row, true);
        const std::vector<F<L>> *B_col = &own_B;
        if(cache_B)
          B_col = &cached_data<L>(B[b], own_B, false);
        else
          gather_convert<L>(B[b], own_B, false);
        const F<L> *Ar = A_row.data(), *Bc = B_col->data();
        for(El::Int lj = 0; lj < M.LocalWidth(); ++lj)
          {
            const size_t j = M.GlobalCol(lj);
            for(El::Int li = 0; li < M.LocalHeight(); ++li)
              {
                const size_t i = M.GlobalRow(li);
                F<L> v;
                if(C != nullptr)
                  {
                    // read before the write: C may be the output
                    const F<L> c = fastsolve::from_bigfloat<L>(
                      (*C)[b].LockedMatrix().CRef(li, lj));
                    v = dotu<L>(Ar + i * n, 1, Bc + j * n, 1, n, &c, 1);
                  }
                else
                  v = -dotu<L>(Ar + i * n, 1, Bc + j * n, 1, n);
                fastsolve::to_bigfloat<L>(v, M.Matrix()(li, lj));
              }
          }
      }
  }

  template <int L>
  void schur_rhs_L(const std::vector<size_t> &num_points,
                   const std::vector<size_t> &dims,
                   const std::vector<El::DistMatrix<El::BigFloat>> &bases,
                   const std::vector<El::DistMatrix<El::BigFloat>> &dual_residues,
                   const std::vector<El::DistMatrix<El::BigFloat>> &Z,
                   std::vector<El::DistMatrix<El::BigFloat>> &dx)
  {
    const size_t num_blocks = num_points.size();
    ASSERT_EQUAL(dims.size(), num_blocks);
    ASSERT_EQUAL(dx.size(), num_blocks);
    ASSERT_EQUAL(dual_residues.size(), num_blocks);
    ASSERT_EQUAL(Z.size(), 2 * num_blocks);
    ASSERT_EQUAL(bases.size(), 2 * num_blocks);
    std::vector<F<L>> d, Zr[2], own_Q[2], s, t;
    for(size_t bi = 0; bi < num_blocks; ++bi)
      {
        const int64_t N = num_points[bi], dim = dims[bi],
                      E = dim * (dim + 1) / 2 * N;
        auto &dx_block = dx[bi];
        ASSERT_EQUAL(dx_block.Height(), E);
        ASSERT_EQUAL(dx_block.Width(), 1);
        const El::Grid &grid = dx_block.Grid();
        gather_convert<L>(dual_residues[bi], d, false);
        ASSERT_EQUAL(d.size(), (size_t)E);
        int64_t m[2];
        const std::vector<F<L>> *Qc[2];
        for(int parity = 0; parity < 2; ++parity)
          {
            const auto &Q = bases[2 * bi + parity];
            m[parity] = Q.Height();
            ASSERT_EQUAL(Q.Width(), N);
            ASSERT_EQUAL(Z[2 * bi + parity].Height(), m[parity] * dim);
            Qc[parity] = &cached_data<L>(Q, own_Q[parity], false);
            gather_convert<L>(Z[2 * bi + parity], Zr[parity], true);
          }
        const int p = grid.Size(), q = grid.VCRank();
        const int64_t e0 = split_begin(E, q, p), e1 = split_begin(E, q + 1, p);
        s.resize(E);
        t.resize(m[0] + m[1]);
        for(int64_t e = e0; e < e1; ++e)
          {
            const int64_t off = e / N, k = e % N;
            int64_t c, r;
            unpack_lower(off, c, r);
            // t = Z(r m.., c m..) q_k for both parities; then the anchor
            int64_t anchor = d[e].e;
            for(int parity = 0, o = 0; parity < 2; o += m[parity], ++parity)
              {
                const int64_t mp = m[parity], W = mp * dim;
                const F<L> *Zp = Zr[parity].data(),
                           *qk = Qc[parity]->data() + k * mp;
                for(int64_t i = 0; i < mp; ++i)
                  {
                    t[o + i] = dotu<L>(Zp + (r * mp + i) * W + c * mp, 1, qk,
                                       1, int(mp));
                    anchor = std::max(anchor, (int64_t)t[o + i].e + qk[i].e);
                  }
              }
            if(anchor < fastsolve::EZERO / 2)
              {
                s[e] = F<L>();
                continue;
              }
            fastsolve::Acc<L> acc;
            acc.init(anchor);
            acc.add(d[e]);
            for(int parity = 0, o = 0; parity < 2; o += m[parity], ++parity)
              {
                const F<L> *qk = Qc[parity]->data() + k * m[parity];
                for(int64_t i = 0; i < m[parity]; ++i)
                  fastsolve::addmul_upper<L>(acc, qk[i], t[o + i], 0);
              }
            s[e] = -acc.get();
          }
        all_gather_split<L>(s, E, 1, grid);
        for(El::Int lj = 0; lj < dx_block.LocalWidth(); ++lj)
          for(El::Int li = 0; li < dx_block.LocalHeight(); ++li)
            fastsolve::to_bigfloat<L>(s[dx_block.GlobalRow(li)],
                                      dx_block.Matrix()(li, lj));
      }
  }

  template <int L>
  void weighted_sum_L(const std::vector<size_t> &num_points,
                      const std::vector<size_t> &dims,
                      const std::vector<El::DistMatrix<El::BigFloat>> &bases,
                      const std::vector<El::DistMatrix<El::BigFloat>> &a,
                      const std::vector<El::DistMatrix<El::BigFloat>> *C,
                      const int sign,
                      std::vector<El::DistMatrix<El::BigFloat>> &result)
  {
    const size_t num_blocks = num_points.size();
    if(C != nullptr)
      ASSERT_EQUAL(C->size(), result.size());
    ASSERT_EQUAL(dims.size(), num_blocks);
    ASSERT_EQUAL(a.size(), num_blocks);
    ASSERT_EQUAL(result.size(), 2 * num_blocks);
    ASSERT_EQUAL(bases.size(), 2 * num_blocks);
    std::vector<F<L>> av, own_Q, W;
    for(size_t bi = 0; bi < num_blocks; ++bi)
      {
        const int64_t N = num_points[bi], dim = dims[bi],
                      subs = dim * (dim + 1) / 2;
        gather_convert<L>(a[bi], av, false);
        ASSERT_EQUAL(av.size(), (size_t)(subs * N));
        for(int parity = 0; parity < 2; ++parity)
          {
            const auto &Q = bases[2 * bi + parity];
            const int64_t m = Q.Height();
            ASSERT_EQUAL(Q.Width(), N);
            auto &M = result[2 * bi + parity];
            ASSERT_EQUAL(M.Height(), m * dim);
            ASSERT_EQUAL(M.Width(), m * dim);
            // Q row-major (row i at i N); W = Q diag(a_off) for every
            // sub-block off, rounded once per entry (El's DiagonalScale)
            const F<L> *Qr = cached_data<L>(Q, own_Q, true).data();
            // (halved exactly on the off-diagonal sub-blocks, El's alpha)
            W.resize(subs * m * N);
            for(int64_t off = 0; off < subs; ++off)
              {
                int64_t cb, rb;
                unpack_lower(off, cb, rb);
                const int shift = cb == rb ? 0 : -1;
                for(int64_t j = 0; j < m; ++j)
                  for(int64_t k = 0; k < N; ++k)
                    W[(off * m + j) * N + k] = fastsolve::ldexp(
                      Qr[j * N + k] * av[off * N + k], shift);
              }
            const El::DistMatrix<El::BigFloat> *Cb = nullptr;
            if(C != nullptr)
              {
                Cb = &(*C)[2 * bi + parity];
                ASSERT(Cb->Height() == M.Height() && Cb->Width() == M.Width()
                         && Cb->LocalHeight() == M.LocalHeight()
                         && Cb->LocalWidth() == M.LocalWidth()
                         && Cb->ColAlign() == M.ColAlign()
                         && Cb->RowAlign() == M.RowAlign()
                         && &Cb->Grid() == &M.Grid(),
                       "fixedWidthConstraintSums: the addend and the output "
                       "differ in layout");
              }
            for(El::Int lj = 0; lj < M.LocalWidth(); ++lj)
              for(El::Int li = 0; li < M.LocalHeight(); ++li)
                {
                  // MakeSymmetric(UPPER): (R, C) with R > C is (C, R)
                  int64_t R = M.GlobalRow(li), C = M.GlobalCol(lj);
                  if(R > C)
                    std::swap(R, C);
                  const int64_t rb = R / m, i = R % m, cb = C / m, j = C % m,
                                off = cb * (cb + 1) / 2 + rb;
                  // El: Gemm(Q, scaled_bases^T): sum_k Q_ik (Q_jk a_k),
                  // then (callers) + sign C, here in the same accumulation
                  // from C's local entry
                  F<L> v;
                  const F<L> *Qi = Qr + i * N, *Wj = &W[(off * m + j) * N];
                  if(Cb != nullptr)
                    {
                      F<L> c = fastsolve::from_bigfloat<L>(
                        Cb->LockedMatrix().CRef(li, lj));
                      if(sign < 0)
                        c = -c;
                      v = dotu<L>(Qi, 1, Wj, 1, int(N), &c, 0);
                    }
                  else
                    v = dotu<L>(Qi, 1, Wj, 1, int(N));
                  fastsolve::to_bigfloat<L>(v, M.Matrix()(li, lj));
                }
          }
      }
  }
}

namespace
{
  // The factor of A in A's lower triangle, or (A unchanged) the first
  // non-positive pivot. The pivot is all-reduced over A's grid before
  // anything is written, so every rank of the grid returns the same value
  // and A is either factored on every rank or left as it was on every rank.
  template <int L> int64_t cholesky_L(El::DistMatrix<El::BigFloat> &A)
  {
    const int64_t n = A.Height();
    ASSERT_EQUAL(A.Width(), n);
    std::vector<F<L>> Ar, Lr;
    gather_convert<L>(A, Ar, true);
    Lr.assign(n * n, F<L>());
    int64_t bad = -1;
    for(int64_t i = 0; i < n && bad < 0; ++i)
      for(int64_t j = 0; j <= i; ++j)
        {
          const F<L> s = dotu<L>(&Lr[i * n], 1, &Lr[j * n], 1, int(j),
                                 &Ar[i * n + j], 1);
          if(i == j)
            {
              if(s.iszero() || s.s
                 || Fixed_Width_Stages::cholesky_test_fail_rank()
                      == A.Grid().Rank())
                {
                  bad = i;
                  break;
                }
              Lr[i * n + i] = fastsolve::sqrt(s);
            }
          else
            Lr[i * n + j] = s / Lr[j * n + j];
        }
    if(A.Grid().Size() > 1)
      {
        // the lowest failing pivot of any rank (n: none)
        long long mine = bad < 0 ? n : bad, lowest = n;
        MPI_Allreduce(&mine, &lowest, 1, MPI_LONG_LONG, MPI_MIN,
                      A.Grid().Comm().comm);
        bad = lowest < n ? int64_t(lowest) : -1;
      }
    if(bad >= 0)
      return bad;
    for(El::Int lj = 0; lj < A.LocalWidth(); ++lj)
      for(El::Int li = 0; li < A.LocalHeight(); ++li)
        {
          const int64_t i = A.GlobalRow(li), j = A.GlobalCol(lj);
          if(i >= j)
            fastsolve::to_bigfloat<L>(Lr[i * n + j], A.Matrix()(li, lj));
        }
    return -1;
  }
}

namespace
{
  // A <- L^-1 A L^-T (fixed_width_stages.hxx, congruence_block)
  template <int L>
  void congruence_L(const El::DistMatrix<El::BigFloat> &Lc,
                    El::DistMatrix<El::BigFloat> &A)
  {
    const int64_t n = A.Height();
    ASSERT_EQUAL(A.Width(), n);
    ASSERT_EQUAL(Lc.Height(), n);
    ASSERT_EQUAL(Lc.Width(), n);
    if(n == 0)
      return;
    std::vector<F<L>> Lr, Ar;
    gather_convert<L>(Lc, Lr, true);
    gather_convert<L>(A, Ar, true);
    // M = L^-1 A, column-major: column j is L^-1 (column j of A).
    // Each rank of A's grid makes its share of the columns and the grid
    // all-gathers them; a column is made the same way on any rank.
    std::vector<F<L>> M((size_t)n * n);
    const int p = A.Grid().Size(), q = A.Grid().VCRank();
    for(int64_t j = fastsolve::dist::split_begin(n, q, p),
                j1 = fastsolve::dist::split_begin(n, q + 1, p);
        j < j1; ++j)
      {
        F<L> *m = &M[(size_t)j * n];
        for(int64_t i = 0; i < n; ++i)
          m[i] = dotu<L>(&Lr[(size_t)i * n], 1, m, 1, int(i),
                         &Ar[(size_t)i * n + j], 1)
                 / Lr[(size_t)i * n + i];
      }
    fastsolve::dist::all_gather_split<L>(M, n, n, A.Grid());
    // column j of L^-1 M^T is L^-1 (row j of M), for the local columns
    std::vector<F<L>> c(n);
    for(El::Int lj = 0; lj < A.LocalWidth(); ++lj)
      {
        const int64_t j = A.GlobalCol(lj);
        for(int64_t i = 0; i < n; ++i)
          c[i] = dotu<L>(&Lr[(size_t)i * n], 1, c.data(), 1, int(i),
                         &M[(size_t)i * n + j], 1)
                 / Lr[(size_t)i * n + i];
        for(El::Int li = 0; li < A.LocalHeight(); ++li)
          fastsolve::to_bigfloat<L>(c[A.GlobalRow(li)], A.Matrix()(li, lj));
      }
  }
}

#define FIXED_WIDTH_SWITCH(limbs, CALL)                                       \
  switch(limbs)                                                               \
    {                                                                         \
    case 2: CALL(2); break;                                                   \
    case 3: CALL(3); break;                                                   \
    case 4: CALL(4); break;                                                   \
    case 5: CALL(5); break;                                                   \
    case 6: CALL(6); break;                                                   \
    case 7: CALL(7); break;                                                   \
    case 8: CALL(8); break;                                                   \
    case 9: CALL(9); break;                                                   \
    case 10: CALL(10); break;                                                 \
    case 11: CALL(11); break;                                                 \
    case 12: CALL(12); break;                                                 \
    case 13: CALL(13); break;                                                 \
    case 14: CALL(14); break;                                                 \
    case 15: CALL(15); break;                                                 \
    case 16: CALL(16); break;                                                 \
    default:                                                                  \
      RUNTIME_ERROR("fixed-width stages: unsupported number of limbs: ",      \
                    limbs, " (supported: 2 to 16)");                          \
    }

namespace Fixed_Width_Stages
{
  void minus_product_blocks(
    const std::vector<El::DistMatrix<El::BigFloat>> &A,
    const std::vector<El::DistMatrix<El::BigFloat>> &B,
    const std::vector<El::DistMatrix<El::BigFloat>> *C,
    std::vector<El::DistMatrix<El::BigFloat>> &out, const int limbs,
    const bool cache_B)
  {
#define CALL(NL) minus_product_L<NL>(A, B, C, out, cache_B)
    FIXED_WIDTH_SWITCH(limbs, CALL)
#undef CALL
  }
  void schur_rhs_blocks(
    const std::vector<size_t> &num_points, const std::vector<size_t> &dims,
    const std::vector<El::DistMatrix<El::BigFloat>> &bases,
    const std::vector<El::DistMatrix<El::BigFloat>> &dual_residues,
    const std::vector<El::DistMatrix<El::BigFloat>> &Z,
    std::vector<El::DistMatrix<El::BigFloat>> &dx, const int limbs)
  {
#define CALL(NL) schur_rhs_L<NL>(num_points, dims, bases, dual_residues, Z, dx)
    FIXED_WIDTH_SWITCH(limbs, CALL)
#undef CALL
  }
  void weighted_sum_blocks(
    const std::vector<size_t> &num_points, const std::vector<size_t> &dims,
    const std::vector<El::DistMatrix<El::BigFloat>> &bases,
    const std::vector<El::DistMatrix<El::BigFloat>> &a,
    const std::vector<El::DistMatrix<El::BigFloat>> *C, const int sign,
    std::vector<El::DistMatrix<El::BigFloat>> &result, const int limbs)
  {
#define CALL(NL) weighted_sum_L<NL>(num_points, dims, bases, a, C, sign, result)
    FIXED_WIDTH_SWITCH(limbs, CALL)
#undef CALL
  }

  int64_t cholesky_pivot(El::DistMatrix<El::BigFloat> &A, const int limbs)
  {
    int64_t bad = -1;
#define CALL(NL) bad = cholesky_L<NL>(A)
    FIXED_WIDTH_SWITCH(limbs, CALL)
#undef CALL
    return bad;
  }
  void congruence_block(const El::DistMatrix<El::BigFloat> &L,
                        El::DistMatrix<El::BigFloat> &A, const int limbs)
  {
#define CALL(NL) congruence_L<NL>(L, A)
    FIXED_WIDTH_SWITCH(limbs, CALL)
#undef CALL
  }
  bool congruence(const std::vector<El::DistMatrix<El::BigFloat>> &L,
                  std::vector<El::DistMatrix<El::BigFloat>> &A)
  {
    if(Fixed_Width_Bilinear::stage_limbs().cholesky == 0)
      return false;
    // At the BigFloats' precision, not the kernels' (the frame lowers
    // those to 128 bits): the step length reads the congruence rounded to
    // double, and with an ill-conditioned factor (cond(L)^2 ~ 1e40 near the
    // end of a call) 3 limbs could move that rounding where El's 256-bit
    // congruence doesn't (seen in one call: every row the same, but steps
    // apart at 1e-15 from row 5)
    const int limbs = fastsolve::mpf_prec_limbs(El::gmp::Precision());
    if(!Fixed_Width_Bilinear::supported(limbs))
      return false;
    ASSERT_EQUAL(L.size(), A.size());
    for(size_t b = 0; b < A.size(); ++b)
      congruence_block(L[b], A[b], limbs);
    return true;
  }
  void cholesky_block(El::DistMatrix<El::BigFloat> &A, const int limbs)
  {
    const int64_t bad = cholesky_pivot(A, limbs);
    if(bad >= 0)
      throw std::runtime_error(
        "fixedWidthCholesky: the matrix is not positive definite (pivot "
        + std::to_string(bad) + ")");
  }
  bool &cholesky_fallback()
  {
    static bool on = true;  // test hook (unit test of the throw)
    return on;
  }
  size_t &cholesky_fallbacks()
  {
    static size_t n = 0;
    return n;
  }
  int &cholesky_test_fail_rank()
  {
    static int r = -1;
    return r;
  }
  bool cholesky(El::DistMatrix<El::BigFloat> &A, const std::string &name,
                const size_t block_index, const size_t parity)
  {
    const int limbs = Fixed_Width_Bilinear::stage_limbs().cholesky;
    if(limbs == 0)
      return false;
    const int64_t bad = cholesky_pivot(A, limbs);
    if(bad < 0)
      return true;
    if(!cholesky_fallback())
      throw std::runtime_error(
        "fixedWidthCholesky: the matrix is not positive definite (pivot "
        + std::to_string(bad) + "; the fallback is off)");
    // A is as it was (cholesky_L writes nothing on a failed pivot, on
    // any rank of the grid): the block's Cholesky again with El's GMP code,
    // which throws as without the option if A is not positive definite there
    // either
    const size_t count = ++cholesky_fallbacks();
    if(A.Grid().Rank() == 0 && (count <= 20 || (count & (count - 1)) == 0))
      PRINT_WARNING("fixedWidthCholesky: non-positive pivot ", bad, " of ",
                    A.Height(), " at ", limbs, " limbs in ", name,
                    " block_index=", block_index, " parity=", parity,
                    " (MPI rank ", El::mpi::Rank(),
                    "); re-running this block's Cholesky with stock GMP ",
                    "(El) at ", El::gmp::Precision(), " bits. Fallbacks on ",
                    "this rank so far: ", count,
                    count >= 20 ? " (from now on reported at powers of 2)"
                                : "");
    El::Cholesky(El::UpperOrLowerNS::LOWER, A);
    return true;
  }

  namespace
  {
    void local_structure(const Block_Info &block_info,
                         std::vector<size_t> &num_points,
                         std::vector<size_t> &dims)
    {
      num_points.clear();
      dims.clear();
      for(const size_t block_index : block_info.block_indices)
        {
          num_points.push_back(block_info.num_points[block_index]);
          dims.push_back(block_info.dimensions[block_index]);
        }
    }
  }

  bool minus_product(const std::vector<El::DistMatrix<El::BigFloat>> &A,
                     const std::vector<El::DistMatrix<El::BigFloat>> &B,
                     const std::vector<El::DistMatrix<El::BigFloat>> *C,
                     std::vector<El::DistMatrix<El::BigFloat>> &out,
                     Timers *timers)
  {
    const int limbs = Fixed_Width_Bilinear::stage_limbs().products;
    if(limbs == 0)
      return false;
    std::optional<Scoped_Timer> t;
    if(timers != nullptr)
      t.emplace(*timers, "fixed_product");
    // -XY (no C): B = Y, gathered once a row and kept for the search
    // direction's Z and dY; R - dX dY: B = dY, gathered for this use only
    minus_product_blocks(A, B, C, out, limbs, C == nullptr);
    return true;
  }

  bool schur_rhs(const Block_Info &block_info, const SDP &sdp,
                 const Block_Vector &dual_residues,
                 const Paired_Block_Diagonal_Matrix &Z, Block_Vector &dx,
                 Timers *timers)
  {
    const int limbs = Fixed_Width_Bilinear::stage_limbs().sums;
    if(limbs == 0)
      return false;
    std::optional<Scoped_Timer> t;
    if(timers != nullptr)
      t.emplace(*timers, "fixed_schur_rhs");
    std::vector<size_t> num_points, dims;
    local_structure(block_info, num_points, dims);
    schur_rhs_blocks(num_points, dims, sdp.bilinear_bases,
                     dual_residues.blocks, Z.blocks, dx.blocks, limbs);
    return true;
  }

  bool weighted_sum(const Block_Info &block_info, const SDP &sdp,
                    const Block_Vector &a,
                    const Paired_Block_Diagonal_Matrix *C, const int sign,
                    Paired_Block_Diagonal_Matrix &result, Timers *timers)
  {
    const int limbs = Fixed_Width_Bilinear::stage_limbs().sums;
    if(limbs == 0)
      return false;
    std::optional<Scoped_Timer> t;
    if(timers != nullptr)
      t.emplace(*timers, "fixed_weighted_sum");
    std::vector<size_t> num_points, dims;
    local_structure(block_info, num_points, dims);
    weighted_sum_blocks(num_points, dims, sdp.bilinear_bases, a.blocks,
                        C != nullptr ? &C->blocks : nullptr, sign,
                        result.blocks, limbs);
    return true;
  }
}
