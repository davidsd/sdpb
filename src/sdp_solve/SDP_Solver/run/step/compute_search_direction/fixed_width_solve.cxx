// See fixed_width_solve.hxx. The fixed-width
// floats and accumulator are fp.hxx's; the
// dot kernel is dot_upper.hxx's dotu; gathers and splits: distributed.hxx.

#include "fixed_width_solve.hxx"

#include "sdpb_util/assert.hxx"
#include "sdpb_util/fixed_width/bigfloat.hxx"
#include "sdpb_util/fixed_width/dot_upper.hxx"
#include "sdpb_util/fixed_width/distributed.hxx"

#include <climits>
#include <cmath>
#include <map>
#include <optional>
#include <utility>

namespace
{
  using fastsolve::F;
  using fastsolve::dotu;
  using fastsolve::dist::all_gather_split;
  using fastsolve::dist::cached_data;
  using fastsolve::dist::gather_convert;
  using fastsolve::dist::split_begin;

  template <int L>
  void solve_L(const std::vector<El::DistMatrix<El::BigFloat>> &L_X,
               const std::vector<El::DistMatrix<El::BigFloat>> &A,
               const std::vector<El::DistMatrix<El::BigFloat>> &B,
               const std::vector<El::DistMatrix<El::BigFloat>> &C,
               const int sign, std::vector<El::DistMatrix<El::BigFloat>> &out,
               Timers *timers)
  {
    const size_t num_blocks = A.size();
    ASSERT_EQUAL(L_X.size(), num_blocks);
    ASSERT_EQUAL(B.size(), num_blocks);
    ASSERT_EQUAL(C.size(), num_blocks);
    ASSERT_EQUAL(out.size(), num_blocks);
    struct Work
    {
      int n = 0;
      std::vector<F<L>> own_L, own_Lt, own_B, A_row, C_col, inv, Z;
      const std::vector<F<L>> *L_row = nullptr, *L_col = nullptr,
                              *B_col = nullptr;
    };
    std::vector<Work> work(num_blocks);
    {
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_inputs");
      const F<L> one = fastsolve::from_double<L>(1.0);
      for(size_t b = 0; b < num_blocks; ++b)
        {
          auto &k = work[b];
          k.n = int(A[b].Height());
          ASSERT_EQUAL(A[b].Width(), k.n);
          ASSERT_EQUAL(L_X[b].Height(), k.n);
          ASSERT_EQUAL(B[b].Height(), k.n);
          ASSERT_EQUAL(C[b].Height(), k.n);
          ASSERT_EQUAL(out[b].Height(), k.n);
          k.L_row = &cached_data<L>(L_X[b], k.own_L, true);
          k.L_col = &cached_data<L>(L_X[b], k.own_Lt, false);
          k.B_col = &cached_data<L>(B[b], k.own_B, false);
          gather_convert<L>(A[b], k.A_row, true);
          gather_convert<L>(C[b], k.C_col, false);
          k.inv.resize(k.n);
          for(int i = 0; i < k.n; ++i)
            {
              const F<L> &d = (*k.L_row)[(size_t)i * k.n + i];
              ASSERT(!d.iszero() && !d.s,
                     "fixedWidthSearchDirection: Cholesky factor of X has a "
                     "non-positive diagonal entry at ",
                     i);
              k.inv[i] = one / d;
            }
        }
    }
    {
      // this rank's columns of X^{-1} (A B - C)
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_solve");
      for(size_t b = 0; b < num_blocks; ++b)
        {
          auto &k = work[b];
          const El::Grid &grid = A[b].Grid();
          const int p = grid.Size(), q = grid.VCRank();
          const int64_t n = k.n, c0 = split_begin(n, q, p),
                        c1 = split_begin(n, q + 1, p);
          k.Z.resize(n * n);
          const F<L> *Lr = k.L_row->data(), *Lc = k.L_col->data(),
                     *Bc = k.B_col->data();
          for(int64_t j = c0; j < c1; ++j)
            {
              F<L> *z = &k.Z[j * n];
              // w_i = (A B)_ij - C_ij: one accumulation from C_ij, negated
              for(int64_t i = 0; i < n; ++i)
                z[i] = -dotu<L>(&k.A_row[i * n], 1, Bc + j * n, 1, k.n,
                                &k.C_col[j * n + i], 1);
              // z <- L^{-1} z
              for(int64_t i = 0; i < n; ++i)
                z[i] = dotu<L>(Lr + i * n, 1, z, 1, int(i), &z[i], 1)
                       * k.inv[i];
              // z <- L^{-T} z (column i of L below the diagonal)
              for(int64_t i = n - 1; i >= 0; --i)
                z[i] = dotu<L>(Lc + i * n + i + 1, 1, z + i + 1, 1,
                               int(n - 1 - i), &z[i], 1)
                       * k.inv[i];
            }
        }
    }
    {
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_allgather");
      for(size_t b = 0; b < num_blocks; ++b)
        all_gather_split<L>(work[b].Z, work[b].n, work[b].n, A[b].Grid());
    }
    {
      std::optional<Scoped_Timer> t;
      if(timers != nullptr)
        t.emplace(*timers, "fixed_outputs");
      for(size_t b = 0; b < num_blocks; ++b)
        {
          auto &k = work[b];
          auto &M = out[b];
          const size_t n = k.n;
          for(El::Int lj = 0; lj < M.LocalWidth(); ++lj)
            for(El::Int li = 0; li < M.LocalHeight(); ++li)
              {
                const size_t i = M.GlobalRow(li), j = M.GlobalCol(lj);
                // (Z_ij + Z_ji) / 2, one rounding; the halving is exact
                F<L> v = k.Z[j * n + i] + k.Z[i * n + j];
                v = fastsolve::ldexp(v, -1);
                if(sign < 0)
                  v = -v;
                fastsolve::to_bigfloat<L>(v, M.Matrix()(li, lj));
              }
          std::vector<F<L>>().swap(k.Z);
        }
    }
  }
}

namespace Fixed_Width_Solve
{
  void x_inv_ab_minus_c(
    const std::vector<El::DistMatrix<El::BigFloat>> &L_X,
    const std::vector<El::DistMatrix<El::BigFloat>> &A,
    const std::vector<El::DistMatrix<El::BigFloat>> &B,
    const std::vector<El::DistMatrix<El::BigFloat>> &C, const int sign,
    const int limbs, std::vector<El::DistMatrix<El::BigFloat>> &out,
    Timers *timers)
  {
#define FIXED_WIDTH_CASE(NL)                                                  \
  case NL: solve_L<NL>(L_X, A, B, C, sign, out, timers); break;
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
        RUNTIME_ERROR("fixedWidthSearchDirection: unsupported number of "
                      "limbs: ",
                      limbs, " (supported: 2 to 16)");
      }
#undef FIXED_WIDTH_CASE
  }
}
