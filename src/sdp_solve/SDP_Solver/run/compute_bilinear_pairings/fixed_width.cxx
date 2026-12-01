// See fixed_width.hxx. The fixed-width floats and
// the accumulator are fp.hxx's; the dot
// kernel is dot_upper.hxx's dotu (product scanning, upper columns only).

#include "fixed_width.hxx"
#include "sdpb_util/kernel_precision.hxx"

#include "sdpb_util/assert.hxx"
#include "sdpb_util/fixed_width/bigfloat.hxx"
#include "sdpb_util/fixed_width/dot_upper.hxx"
#include "sdpb_util/fixed_width/distributed.hxx"

#include <climits>
#include <cmath>
#include <map>
#include <memory>
#include <algorithm>
#include <optional>

namespace
{
  using fastsolve::F;
  using fastsolve::dotu;
  using fastsolve::dist::all_gather_split;
  using fastsolve::dist::cached_data;
  using fastsolve::dist::gather_convert;
  using fastsolve::dist::split_begin;

  // fixed_width_schur_complement: the pairings' lower triangles, kept
  // from compute() to schur_complement() (one set, of retained_limbs limbs)
  template <int L> struct Retained
  {
    uint64_t hash = 0;
    std::vector<size_t> block_size, dim;
    std::vector<std::vector<F<L>>> SX, SY;
  };
  template <int L> Retained<L> &retained()
  {
    static Retained<L> r;
    return r;
  }
  int retained_limbs = 0;

  uint64_t
  pairings_hash(const Fixed_Width_Bilinear::Pairings &A_X_inv,
                const Fixed_Width_Bilinear::Pairings &A_Y)
  {
    using fastsolve::dist::local_hash;
    using fastsolve::dist::mix;
    uint64_t h = 0;
    for(const auto *A : {&A_X_inv, &A_Y})
      for(size_t parity = 0; parity < 2; ++parity)
        {
          h = mix(h, (*A)[parity].size());
          for(const auto &Q_block : (*A)[parity])
            {
              h = mix(h, Q_block.size());
              for(const auto &column : Q_block)
                {
                  h = mix(h, column.size());
                  for(const auto &M : column)
                    h = mix(h, local_hash(M));
                }
            }
        }
    return h;
  }

  // x <- L^-1 x, L row-major lower triangular, inv[i] = 1 / L_ii
  // (fastsolve's solve_lower, linalg.hxx)
  template <int L>
  inline void
  solve_lower(const F<L> *Lm, const int n, const F<L> *inv, F<L> *x)
  {
    for(int i = 0; i < n; ++i)
      {
        const F<L> t = dotu<L>(Lm + (size_t)i * n, 1, x, 1, i, &x[i], 1);
        x[i] = t * inv[i];
      }
  }

  // Rows [lo, hi) of column j of the bases outside of which it is
  // exactly zero (bases = 1_dim (x) q is block diagonal, the structure El's
  // pairings use too). The dots and solves below skip the zero
  // entries; the accumulator is exact and zero terms never set its anchor, so
  // the results are bit for bit those of the dense loops (dense_loops(),
  // for the unit test).
  bool dense = false;
  template <int L>
  void nonzero_rows(const F<L> *B, const int64_t n, const int64_t w,
                    std::vector<int64_t> &lo, std::vector<int64_t> &hi)
  {
    lo.assign(w, 0);
    hi.assign(w, n);
    if(dense)
      return;
    for(int64_t j = 0; j < w; ++j)
      {
        const F<L> *b = B + j * n;
        int64_t a = 0, e = n;
        while(a < n && b[a].iszero())
          ++a;
        while(e > a && b[e - 1].iszero())
          --e;
        lo[j] = a;
        hi[j] = e;
      }
  }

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

  template <int L> struct Block_Work
  {
    int n = 0, w = 0;
    size_t block_size = 0, dim = 0;
    const El::Grid *grid = nullptr;
    std::vector<F<L>> own_bases;
    const std::vector<F<L>> *B = nullptr; // n x w, column-major
    std::vector<F<L>> L_row, inv, Y_row;  // n x n, row-major
    std::vector<F<L>> T, Y_Q;             // n x w, column-major
    // lower triangles (u >= v at u (u + 1) / 2 + v) of T^T T and B^T Y_Q
    std::vector<F<L>> SX, SY;
    std::vector<int64_t> lo, hi; // nonzero rows of B's columns
  };

  template <int L>
  void compute_L(const std::vector<size_t> &block_sizes,
                 const std::vector<size_t> &dims,
                 const std::vector<El::DistMatrix<El::BigFloat>> &X_cholesky,
                 const std::vector<El::DistMatrix<El::BigFloat>> &Y,
                 const std::vector<El::DistMatrix<El::BigFloat>> &bases,
                 Fixed_Width_Bilinear::Pairings &A_X_inv,
                 Fixed_Width_Bilinear::Pairings &A_Y, Timers *timers)
  {
    const size_t num_blocks = bases.size();
    ASSERT_EQUAL(X_cholesky.size(), num_blocks);
    ASSERT_EQUAL(Y.size(), num_blocks);
    ASSERT_EQUAL(2 * block_sizes.size(), num_blocks);
    ASSERT_EQUAL(2 * dims.size(), num_blocks);
    std::vector<Block_Work<L>> work(num_blocks);
    {
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_inputs");
      for(size_t b = 0; b < num_blocks; ++b)
        {
          auto &k = work[b];
          k.grid = &bases[b].Grid();
          k.n = int(bases[b].Height());
          k.w = int(bases[b].Width());
          k.block_size = block_sizes[b / 2];
          k.dim = dims[b / 2];
          ASSERT_EQUAL((size_t)k.w, k.block_size * k.dim);
          ASSERT_EQUAL(X_cholesky[b].Height(), k.n);
          ASSERT_EQUAL(Y[b].Height(), k.n);
          k.B = &cached_data<L>(bases[b], k.own_bases, false);
          nonzero_rows<L>(k.B->data(), k.n, k.w, k.lo, k.hi);
          gather_convert<L>(X_cholesky[b], k.L_row, true);
          gather_convert<L>(Y[b], k.Y_row, true);
          k.inv.resize(k.n);
          const F<L> one = fastsolve::from_double<L>(1.0);
          for(int i = 0; i < k.n; ++i)
            {
              const F<L> &d = k.L_row[(size_t)i * k.n + i];
              ASSERT(!d.iszero() && !d.s,
                     "fixedWidthBilinear: Cholesky factor of X has a "
                     "non-positive diagonal entry at ",
                     i);
              k.inv[i] = one / d;
            }
        }
    }
    {
      // this rank's columns of T = L^-1 B and Y_Q = Y B
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_solve");
      for(auto &k : work)
        {
          const int p = k.grid->Size(), q = k.grid->VCRank();
          const int c0 = int(split_begin(k.w, q, p)),
                    c1 = int(split_begin(k.w, q + 1, p));
          const size_t n = k.n;
          k.T.resize(n * k.w);
          k.Y_Q.resize(n * k.w);
          const F<L> *B = k.B->data();
          for(int j = c0; j < c1; ++j)
            {
              F<L> *x = &k.T[j * n];
              for(size_t i = 0; i < n; ++i)
                x[i] = B[j * n + i];
              // L^-1 x: rows above lo stay zero
              const int64_t lo = k.lo[j], hi = k.hi[j];
              const F<L> *Lm = k.L_row.data();
              for(int64_t i = lo; i < (int64_t)n; ++i)
                {
                  const F<L> t = dotu<L>(Lm + i * n + lo, 1, x + lo, 1,
                                         int(i - lo), &x[i], 1);
                  x[i] = t * k.inv[i];
                }
              for(size_t i = 0; i < n; ++i)
                k.Y_Q[j * n + i] = dotu<L>(&k.Y_row[i * n + lo], 1,
                                           B + j * n + lo, 1, int(hi - lo));
            }
        }
    }
    {
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_allgather");
      for(auto &k : work)
        {
          all_gather_split<L>(k.T, k.w, k.n, *k.grid);
          all_gather_split<L>(k.Y_Q, k.w, k.n, *k.grid);
        }
    }
    {
      // this rank's share of the lower triangles' w (w + 1) / 2 dots
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_pairings");
      for(auto &k : work)
        {
          const int p = k.grid->Size(), q = k.grid->VCRank();
          const int64_t n = k.n, w = k.w, P = w * (w + 1) / 2;
          const int64_t s0 = split_begin(P, q, p), s1 = split_begin(P, q + 1, p);
          k.SX.resize(P);
          k.SY.resize(P);
          const F<L> *B = k.B->data(), *T = k.T.data(), *YQ = k.Y_Q.data();
          int64_t u, v;
          unpack_lower(s0, u, v);
          for(int64_t s = s0; s < s1; ++s)
            {
              // T_u . T_v; El's B^T Y_Q made symmetric from its lower
              // triangle: entry (u, v), u >= v, is B_u . (Y_Q)_v
              // T_u is zero above lo_u; B_u outside [lo_u, hi_u)
              const int64_t a = std::max(k.lo[u], k.lo[v]);
              k.SX[s] = dotu<L>(T + u * n + a, 1, T + v * n + a, 1,
                                int(n - a));
              k.SY[s] = dotu<L>(B + u * n + k.lo[u], 1, YQ + v * n + k.lo[u],
                                1, int(k.hi[u] - k.lo[u]));
              if(++v > u)
                {
                  ++u;
                  v = 0;
                }
            }
          std::vector<F<L>>().swap(k.T);
          std::vector<F<L>>().swap(k.Y_Q);
        }
    }
    {
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_allgather_pairings");
      for(auto &k : work)
        {
          const int64_t P = int64_t(k.w) * (k.w + 1) / 2;
          all_gather_split<L>(k.SX, P, 1, *k.grid);
          all_gather_split<L>(k.SY, P, 1, *k.grid);
        }
    }
    {
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_outputs");
      // the structure of compute_A_X_inv and compute_A_Y
      //
      // When the Schur stage keeps the lower triangles (below),
      // it reads them and not A_X_inv or A_Y. The solver's other readers of
      // the pairings (the dual residues and their scale) read only the
      // diagonals of A_Y's sub-blocks. Then each sub-block is written as its
      // diagonal, a block_size x 1 column on the block's grid (aligned 0, as
      // El's copy of GetDiagonal into a DistMatrix), with the same values;
      // the full sub-blocks of compute_A_X_inv and compute_A_Y would hold
      // dim^2 block_size^2 BigFloats per parity and pairing, the solver's
      // largest El structure (47% of a rank's heap on an Ising problem, with the
      // lower triangles).
      const bool diagonal_only
        = Fixed_Width_Bilinear::stage_limbs().schur == L;
      A_X_inv[0].resize(num_blocks);
      A_X_inv[1].resize(num_blocks);
      A_Y[0].resize(num_blocks / 2);
      A_Y[1].resize(num_blocks / 2);
      for(size_t b = 0; b < num_blocks; ++b)
        {
          auto &k = work[b];
          const size_t bs = k.block_size, dim = k.dim;
          auto lower = [](const std::vector<F<L>> &S, const size_t u,
                          const size_t v) -> const F<L> & {
            return u >= v ? S[u * (u + 1) / 2 + v] : S[v * (v + 1) / 2 + u];
          };
          const size_t parity = b % 2, Q_index = b / 2;
          auto &AX = A_X_inv[parity][Q_index];
          auto &AY = A_Y[parity][Q_index];
          AX.resize(dim);
          AY.resize(dim);
          for(size_t cb = 0; cb < dim; ++cb)
            {
              AX[cb].clear();
              AX[cb].reserve(dim);
              AY[cb].clear();
              AY[cb].reserve(dim);
              for(size_t rb = 0; rb < dim; ++rb)
                {
                  if(diagonal_only)
                    {
                      // entry (i, i) of the sub-blocks below
                      AX[cb].emplace_back(bs, 1, *k.grid);
                      AY[cb].emplace_back(bs, 1, *k.grid);
                      auto &DX = AX[cb].back(), &DY = AY[cb].back();
                      for(El::Int lj = 0; lj < DX.LocalWidth(); ++lj)
                        for(El::Int li = 0; li < DX.LocalHeight(); ++li)
                          {
                            const size_t i = DX.GlobalRow(li);
                            fastsolve::to_bigfloat<L>(
                              lower(k.SX, cb * bs + i, rb * bs + i),
                              DX.Matrix()(li, lj));
                            fastsolve::to_bigfloat<L>(
                              lower(k.SY, cb * bs + i, rb * bs + i),
                              DY.Matrix()(li, lj));
                          }
                      continue;
                    }
                  // compute_A_X_inv: View(A, cb bs, rb bs, bs, bs), Align(0, 0)
                  AX[cb].emplace_back(bs, bs, *k.grid);
                  AX[cb].back().Align(0, 0);
                  auto &MX = AX[cb].back();
                  for(El::Int lj = 0; lj < MX.LocalWidth(); ++lj)
                    for(El::Int li = 0; li < MX.LocalHeight(); ++li)
                      fastsolve::to_bigfloat<L>(
                        lower(k.SX, cb * bs + MX.GlobalRow(li),
                              rb * bs + MX.GlobalCol(lj)),
                        MX.Matrix()(li, lj));
                  // compute_A_Y: Transpose(LockedView(A, cb bs, rb bs, bs, bs))
                  AY[cb].emplace_back(bs, bs, *k.grid);
                  auto &MY = AY[cb].back();
                  for(El::Int lj = 0; lj < MY.LocalWidth(); ++lj)
                    for(El::Int li = 0; li < MY.LocalHeight(); ++li)
                      fastsolve::to_bigfloat<L>(
                        lower(k.SY, cb * bs + MY.GlobalCol(lj),
                              rb * bs + MY.GlobalRow(li)),
                        MY.Matrix()(li, lj));
                }
            }
          if(Fixed_Width_Bilinear::stage_limbs().schur != L)
            {
              std::vector<F<L>>().swap(k.SX);
              std::vector<F<L>>().swap(k.SY);
            }
        }
      if(Fixed_Width_Bilinear::stage_limbs().schur == L)
        {
          auto &r = retained<L>();
          r.block_size.resize(num_blocks);
          r.dim.resize(num_blocks);
          r.SX.resize(num_blocks);
          r.SY.resize(num_blocks);
          for(size_t b = 0; b < num_blocks; ++b)
            {
              r.block_size[b] = work[b].block_size;
              r.dim[b] = work[b].dim;
              r.SX[b].swap(work[b].SX);
              r.SY[b].swap(work[b].SY);
            }
          r.hash = pairings_hash(A_X_inv, A_Y);
          retained_limbs = L;
        }
    }
  }

  // one accumulation of sum_t x[t] y[t] (t < n), rounded once
  template <int L>
  inline F<L> dot_ptrs(const F<L> *const *x, const F<L> *const *y, const int n)
  {
    int64_t E = (int64_t)2 * fastsolve::EZERO;
    for(int t = 0; t < n; ++t)
      E = std::max(E, (int64_t)x[t]->e + y[t]->e);
    if(E < fastsolve::EZERO / 2)
      return F<L>();
    fastsolve::Acc<L> acc;
    acc.init(E);
    for(int t = 0; t < n; ++t)
      fastsolve::addmul_upper<L>(acc, *x[t], *y[t], 0);
    return acc.get();
  }

  template <int L>
  bool schur_L(const Fixed_Width_Bilinear::Pairings &A_X_inv,
               const Fixed_Width_Bilinear::Pairings &A_Y,
               std::vector<El::DistMatrix<El::BigFloat>> &schur_blocks,
               const Fixed_Width_Bilinear::Schur_Sink &emit)
  {
    auto &r = retained<L>();
    // the same check on every rank: all of them use the kept pairings, or none
    int ok = r.SX.size() == 2 * schur_blocks.size()
             && r.hash == pairings_hash(A_X_inv, A_Y);
    ok = El::mpi::AllReduce(ok, El::mpi::MIN, El::mpi::COMM_WORLD);
    if(!ok)
      return false;
    for(size_t Q = 0; Q < schur_blocks.size(); ++Q)
      {
        auto &layout = schur_blocks[Q];
        const int64_t bs = r.block_size[2 * Q], dim = r.dim[2 * Q];
        auto fill = [&](El::DistMatrix<El::BigFloat> &M) {
          ASSERT_EQUAL(M.Height(), bs * dim * (dim + 1) / 2);
          ASSERT_EQUAL(M.Width(), M.Height());
          const std::vector<F<L>> *SX[2] = {&r.SX[2 * Q], &r.SX[2 * Q + 1]},
                                  *SY[2] = {&r.SY[2 * Q], &r.SY[2 * Q + 1]};
          // AX[cb][rb](i, j) = S_X(cb bs + i, rb bs + j), AY[cb][rb](i, j) =
          // S_Y(cb bs + j, rb bs + i) (compute_A_Y's transpose), S's symmetric
          auto at = [](const std::vector<F<L>> &S, const int64_t u,
                       const int64_t v) -> const F<L> * {
            return u >= v ? &S[u * (u + 1) / 2 + v] : &S[v * (v + 1) / 2 + u];
          };
          for(El::Int lj = 0; lj < M.LocalWidth(); ++lj)
            for(El::Int li = 0; li < M.LocalHeight(); ++li)
              {
                // MakeSymmetric(LOWER): (R, C) with R < C is (C, R)
                int64_t R = M.GlobalRow(li), C = M.GlobalCol(lj);
                if(R < C)
                  std::swap(R, C);
                int64_t c0, r0, c1, r1;
                unpack_lower(R / bs, c0, r0);
                unpack_lower(C / bs, c1, r1);
                const int64_t i = R % bs, j = C % bs;
                const F<L> *x[8], *y[8];
                for(int parity = 0; parity < 2; ++parity)
                  {
                    const auto &X = *SX[parity], &Y = *SY[parity];
                    const F<L> **px = x + 4 * parity, **py = y + 4 * parity;
                    // compute_schur_complement's four products, in its order
                    px[0] = at(X, c0 * bs + i, r1 * bs + j);
                    py[0] = at(Y, c1 * bs + j, r0 * bs + i);
                    px[1] = at(X, r0 * bs + i, r1 * bs + j);
                    py[1] = at(Y, c1 * bs + j, c0 * bs + i);
                    px[2] = at(X, c0 * bs + i, c1 * bs + j);
                    py[2] = at(Y, r1 * bs + j, r0 * bs + i);
                    px[3] = at(X, r0 * bs + i, c1 * bs + j);
                    py[3] = at(Y, r1 * bs + j, c0 * bs + i);
                  }
                fastsolve::to_bigfloat<L>(
                  fastsolve::ldexp(dot_ptrs<L>(x, y, 8), -2),
                  M.Matrix()(li, lj));
              }
          if(emit)
            {
              // The pairings for Q will never be read again. Release them
              // before the consumer allocates the factor and its RHS.
              for(size_t parity = 0; parity < 2; ++parity)
                {
                  std::vector<F<L>>().swap(r.SX[2 * Q + parity]);
                  std::vector<F<L>>().swap(r.SY[2 * Q + parity]);
                }
            }
        };
        if(emit)
          emit(layout, bs * dim * (dim + 1) / 2, fill);
        else
          fill(layout);
      }
    return true;
  }
}

namespace Fixed_Width_Bilinear
{
  El::DistMatrix<El::BigFloat>
  sub_block_diagonal(const El::DistMatrix<El::BigFloat> &M)
  {
    if(M.Width() == 1 && M.Height() > 1)
      return El::DistMatrix<El::BigFloat>(M);
    return El::DistMatrix<El::BigFloat>(El::GetDiagonal(M));
  }

  bool whole_sub_blocks(const Pairings &A)
  {
    for(const auto &parity : A)
      for(const auto &Q_block : parity)
        for(const auto &column : Q_block)
          for(const auto &M : column)
            if(M.Width() != M.Height())
              return false;
    return true;
  }

  int limbs(const int64_t requested)
  {
    if(requested > 0)
      return int(requested);
    return fastsolve::mpf_prec_limbs(kernel_precision::bits());
  }
  bool supported(const int limbs) { return limbs >= 2 && limbs <= 16; }

  bool &dense_loops() { return dense; }

  Stage_Limbs &stage_limbs()
  {
    static Stage_Limbs s;
    return s;
  }

  bool
  schur_complement(const Pairings &A_X_inv, const Pairings &A_Y,
                   std::vector<El::DistMatrix<El::BigFloat>> &schur_blocks,
                   Timers *timers, const Schur_Sink &emit)
  {
    if(stage_limbs().schur == 0)
      return false;
    std::optional<Scoped_Timer> t;
    if(timers != nullptr)
      t.emplace(*timers, emit ? "fixed_schur_and_consumer" : "fixed_schur");
    // the same on every rank: retained_limbs is set by every rank's compute()
    const int limbs = retained_limbs;
    bool done = false;
#define FIXED_WIDTH_CASE(NL)                                                  \
  case NL:                                                                    \
    done = schur_L<NL>(A_X_inv, A_Y, schur_blocks, emit);                     \
    retained<NL>() = Retained<NL>();                                          \
    break;
    switch(limbs)
      {
        FIXED_WIDTH_CASE(2)
        FIXED_WIDTH_CASE(3)
        FIXED_WIDTH_CASE(4)
        FIXED_WIDTH_CASE(5)
        FIXED_WIDTH_CASE(6)
        FIXED_WIDTH_CASE(7)
        FIXED_WIDTH_CASE(8)
        FIXED_WIDTH_CASE(9)
        FIXED_WIDTH_CASE(10)
        FIXED_WIDTH_CASE(11)
        FIXED_WIDTH_CASE(12)
        FIXED_WIDTH_CASE(13)
        FIXED_WIDTH_CASE(14)
        FIXED_WIDTH_CASE(15)
        FIXED_WIDTH_CASE(16)
      default: break;
      }
#undef FIXED_WIDTH_CASE
    retained_limbs = 0;
    return done;
  }

  void compute(const std::vector<size_t> &block_sizes,
               const std::vector<size_t> &dims,
               const std::vector<El::DistMatrix<El::BigFloat>> &X_cholesky_blocks,
               const std::vector<El::DistMatrix<El::BigFloat>> &Y_blocks,
               const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
               const int limbs, Pairings &A_X_inv, Pairings &A_Y,
               Timers *timers)
  {
#define FIXED_WIDTH_CASE(NL)                                                  \
  case NL:                                                                    \
    compute_L<NL>(block_sizes, dims, X_cholesky_blocks, Y_blocks,             \
                  bases_blocks, A_X_inv, A_Y, timers);                        \
    break;
    switch(limbs)
      {
        FIXED_WIDTH_CASE(2)
        FIXED_WIDTH_CASE(3)
        FIXED_WIDTH_CASE(4)
        FIXED_WIDTH_CASE(5)
        FIXED_WIDTH_CASE(6)
        FIXED_WIDTH_CASE(7)
        FIXED_WIDTH_CASE(8)
        FIXED_WIDTH_CASE(9)
        FIXED_WIDTH_CASE(10)
        FIXED_WIDTH_CASE(11)
        FIXED_WIDTH_CASE(12)
        FIXED_WIDTH_CASE(13)
        FIXED_WIDTH_CASE(14)
        FIXED_WIDTH_CASE(15)
        FIXED_WIDTH_CASE(16)
      default:
        RUNTIME_ERROR("fixedWidthBilinear: unsupported number of limbs: ",
                      limbs, " (supported: 2 to 16)");
      }
#undef FIXED_WIDTH_CASE
  }
}
