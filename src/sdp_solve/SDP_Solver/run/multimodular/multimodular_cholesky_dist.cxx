#include "multimodular_blas.hxx"
#include "Node_Diag_Exchange.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/Timers/Timers.hxx"

#include <optional>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

// Cholesky of the global Q (A = U^T U, upper triangle) on its [MC,MR] grid
// This is El::cholesky::UpperVariant3Blocked step for step:
// the same panels, redistributions and panel El::LocalTrsm. The trailing
// update
//
//   A22 -= A12^T A12      (El::LocalTrrk, BigFloat Gemm, ~N^3/(3p) per rank)
//
// is done by multimodular BLAS (multimodular_gemm_sub, see Readme.md) on
// each rank's local part of A22, restricted to the global upper triangle;
// the diagonal blocks too if mm_diag (as sdpb calls it), else by
// El::Cholesky.
// El's BigFloat Gemm costs ~100-200 ns per multiply-add; this is the part
// of Cholesky_Q that grows as N^3/p.
//
// As El, the strictly lower triangle of A is not touched.
//
// node_mode (--qCholeskyNodeDiag, --qCholeskyNodeFactor; see
// multimodular_blas.hxx and Node_Diag_Exchange.hxx) changes how the
// diagonal blocks reach every rank and how they are factored, not the
// arithmetic: the factor is bit for bit the same.
namespace
{
  using Clock = std::chrono::steady_clock;
  double seconds_since(const Clock::time_point &start)
  {
    return std::chrono::duration<double>(Clock::now() - start).count();
  }

  // --qCholeskyNodeFactor: multimodular_cholesky_lower(A) with its
  // top-level split shared among the node's ranks, bit for bit the same:
  //   A11 := chol(A11)               every rank (BigFloat, n1 <= base_size)
  //   A21^T := A11^{-1} A21^T        node rank r solves the columns c = r mod R
  //                                  (substitution_trsm: columns independent)
  //   A22 -= A21 A21^T (lower)       node rank r updates the rows i = r mod R
  //                                  (multimodular GEMM: each entry is exact
  //                                  before one rounding, with per-row and
  //                                  per-column scales, so any row subset
  //                                  gives the same entries)
  //   A22 := chol(A22)               every rank
  // with the parts shared through node memory (Node_Diag_Exchange). Only
  // where the serial code's triangular solve is substitution_trsm
  // (n/2 <= base_size, e.g. Cholesky_Q's 64-wide panels); otherwise, or on
  // one rank per node, it is multimodular_cholesky_lower itself.
  void node_cholesky_lower(El::Matrix<El::BigFloat> &A, Node_Diag_Exchange &ex,
                           const Multimodular_Blas_Config &config,
                           Multimodular_Blas_Timings &timings)
  {
    const int n = A.Height();
    const int n1 = n / 2, n2 = n - n1;
    const int R = ex.ranks_on_node(), r = ex.rank_on_node();
    if(n <= config.base_size || n1 > config.base_size || R == 1)
      {
        multimodular_cholesky_lower(A, config, timings);
        return;
      }
    const auto top = El::IR(0, n1), bottom = El::IR(n1, n);
    auto A11 = A(top, top);
    auto A21 = A(bottom, top);
    auto A22 = A(bottom, bottom);
    multimodular_cholesky_lower(A11, config, timings);

    // indices q, q + R, q + 2R, ... below m: node rank q's share
    auto share = [R](const int q, const int m) {
      return q < m ? (m - 1 - q) / R + 1 : 0;
    };
    const size_t S = ex.entry_size();
    {
      El::Matrix<El::BigFloat> X(n1, share(r, n2));
      for(int c = r, l = 0; c < n2; c += R, ++l)
        for(int i = 0; i < n1; ++i)
          X(i, l) = A21.CRef(c, i);
      multimodular_trsm_left_lower(A11, X, config, timings);
      const std::byte *buf = ex.node_all_gather(
        [&](const int q) { return size_t(n1) * size_t(share(q, n2)); }, X);
      for(int q = 0; q < R; ++q)
        {
          const auto *p = reinterpret_cast<const El::byte *>(
            buf + ex.node_offset(q) * S);
          for(int c = q; c < n2; c += R)
            for(int i = 0; i < n1; ++i)
              p = A21.Ref(c, i).Deserialize(p);
        }
    }
    {
      const int m = share(r, n2);
      El::Matrix<El::BigFloat> C(m, n2), Ar(m, n1);
      for(int l = 0; l < m; ++l)
        {
          const int i = r + l * R;
          for(int j = 0; j < n2; ++j)
            C(l, j) = A22.CRef(i, j);
          for(int k = 0; k < n1; ++k)
            Ar(l, k) = A21.CRef(i, k);
        }
      // lower triangle: row i >= column j
      std::vector<int> row_start(n2, 0), row_end(n2, -1);
      for(int j = 0; j < n2; ++j)
        {
          const int l0 = j <= r ? 0 : (j - r + R - 1) / R;
          if(l0 < m)
            {
              row_start[j] = l0;
              row_end[j] = m - 1;
            }
        }
      if(m > 0)
        multimodular_gemm_sub(C, Ar, El::TRANSPOSE, A21, row_start, row_end,
                              config, timings);
      const std::byte *buf = ex.node_all_gather(
        [&](const int q) { return size_t(share(q, n2)) * size_t(n2); }, C);
      for(int q = 0; q < R; ++q)
        {
          const auto *p = reinterpret_cast<const El::byte *>(
            buf + ex.node_offset(q) * S);
          for(int j = 0; j < n2; ++j)
            for(int i = q; i < n2; i += R)
              p = A22.Ref(i, j).Deserialize(p);
        }
    }
    multimodular_cholesky_lower(A22, config, timings);
  }

  // The panel A12 of multimodular_cholesky_upper_dist
  // through node-shared memory, when every rank of the grid is on one node.
  // El's step (A12 to [STAR,MC] and to [STAR,MR], two all-gathers of
  // serialized BigFloats, then every rank's fixed-point form of its rows
  // and columns of A12, which the 31 ranks of a grid column of a 31 x 4 grid
  // all make for the same columns) becomes: each rank writes the fixed-point
  // form of its [STAR,VR] columns of A12 (exponent, length, left and right
  // residues, multimodular_fixed_columns) and their serialized entries into
  // a node-shared window once; after a node barrier every rank reads the
  // residues of its rows and columns of A22 and its own entries of A12.
  // The residues of a column depend only on its entries, so every product
  // and CRT is the one of multimodular_gemm_sub, and A12 gets El's bytes:
  // the factor is the same bit for bit (n14 walk call: 0.74 s of a 1.9 s
  // Cholesky_Q in the two all-gathers).
  //
  // Two buffers alternate between panels, with one node barrier a panel
  // (after the writes): a rank writes panel k + 2's buffer only after the
  // barrier of panel k + 1, which every rank reaches after reading panel k.
  class Node_Panel_Share
  {
  public:
    // nullptr if the grid's ranks are not all on this process's node
    static std::unique_ptr<Node_Panel_Share>
    make(const El::Grid &grid, const El::Int n, const int bsize,
         const Multimodular_Blas_Config &config)
    {
      if(n <= bsize)
        return nullptr;
      MPI_Comm vc_comm = grid.VCComm().comm;
      const int node = node_diag_exchange_test_node() >= 0
                         ? node_diag_exchange_test_node()
                         : Environment::process_node_index();
      ASSERT(node >= 0, "Node_Panel_Share needs an initialized Environment");
      MPI_Comm node_comm;
      MPI_Comm_split(vc_comm, node, grid.VCRank(), &node_comm);
      int node_size;
      MPI_Comm_size(node_comm, &node_size);
      // the same answer on every rank: all on one node, or none of the
      // nodes holds all of them
      if(node_size != grid.Size())
        {
          MPI_Comm_free(&node_comm);
          return nullptr;
        }
      return std::unique_ptr<Node_Panel_Share>(
        new Node_Panel_Share(node_comm, n, bsize, config));
    }
    ~Node_Panel_Share()
    {
      MPI_Win_unlock_all(win);
      MPI_Win_free(&win);
      MPI_Comm_free(&node_comm);
    }
    Node_Panel_Share(const Node_Panel_Share &) = delete;
    Node_Panel_Share &operator=(const Node_Panel_Share &) = delete;

    // Writes this rank's columns of A12 (nb x n2, [STAR,VR]) for panel
    // `panel`, then waits for the node's other ranks.
    void publish(const El::DistMatrix<El::BigFloat, El::STAR, El::VR> &A12,
                 const int panel, const Multimodular_Blas_Config &config)
    {
      const Buffer b = buffer(panel, A12.Height(), A12.Width());
      const auto &M = A12.LockedMatrix();
      const int nb = M.Height(), w = M.Width();
      if(w > 0)
        {
          const size_t P = multimodular_num_primes(nb, config),
                       local = size_t(nb) * w;
          exps.resize(w);
          lens.resize(w);
          left.resize(P * local);
          right.resize(P * local);
          multimodular_fixed_columns(M, config, exps.data(), lens.data(),
                                     left.data(), right.data(), local);
          for(int j = 0; j < w; ++j)
            {
              const El::Int g = A12.GlobalCol(j);
              b.exp[g] = exps[j];
              b.len[g] = lens[j];
              for(size_t q = 0; q < P; ++q)
                {
                  std::copy_n(left.data() + q * local + size_t(j) * nb, nb,
                              b.left + q * b.prime_stride + size_t(g) * nb);
                  std::copy_n(right.data() + q * local + size_t(j) * nb, nb,
                              b.right + q * b.prime_stride + size_t(g) * nb);
                }
              auto *e = reinterpret_cast<El::byte *>(
                b.entries + size_t(g) * nb * entry_bytes);
              for(int l = 0; l < nb; ++l)
                e = M.CRef(l, j).Serialize(e);
            }
        }
      MPI_Win_sync(win);
      MPI_Barrier(node_comm);
      MPI_Win_sync(win);
    }

    // A22 -= A12^T A12 on this rank's part of A22, restricted to the global
    // upper triangle (row_start/row_end), from panel `panel`'s buffer
    void update(El::DistMatrix<El::BigFloat> &A22, const int nb,
                const int panel, const std::vector<int> &row_start,
                const std::vector<int> &row_end,
                const Multimodular_Blas_Config &config,
                Multimodular_Blas_Timings &timings)
    {
      const Buffer b = buffer(panel, nb, A22.Height());
      auto &C = A22.Matrix();
      const El::Int m_loc = A22.LocalHeight(), n_loc = A22.LocalWidth();
      const size_t P = multimodular_num_primes(nb, config);
      const auto start = Clock::now();
      std::vector<long> row_exp(m_loc), col_exp(n_loc);
      std::vector<int> col_len(n_loc);
      A_res.resize(P * m_loc * nb);
      B_res.resize(P * n_loc * nb);
      for(El::Int i = 0; i < m_loc; ++i)
        {
          const El::Int g = A22.GlobalRow(i);
          row_exp[i] = b.exp[g];
          for(size_t q = 0; q < P; ++q)
            {
              const int32_t *src = b.left + q * b.prime_stride + size_t(g) * nb;
              int32_t *dst = A_res.data() + q * m_loc * nb + i;
              for(int l = 0; l < nb; ++l)
                dst[size_t(l) * m_loc] = src[l];
            }
        }
      for(El::Int j = 0; j < n_loc; ++j)
        {
          const El::Int g = A22.GlobalCol(j);
          col_exp[j] = b.exp[g];
          col_len[j] = b.len[g];
          for(size_t q = 0; q < P; ++q)
            std::copy_n(b.right + q * b.prime_stride + size_t(g) * nb, nb,
                        B_res.data() + q * n_loc * nb + size_t(j) * nb);
        }
      timings.to_int_seconds += seconds_since(start);
      multimodular_gemm_sub_fixed(C, nb, A_res.data(), row_exp, B_res.data(),
                                  size_t(n_loc) * nb, col_exp, col_len,
                                  row_start, row_end, config, timings);
    }

    // A12 ([MC,MR]) := panel `panel`'s entries, as El's A12 = A12_STAR_MR
    void write_back(El::DistMatrix<El::BigFloat> &A12, const int panel)
    {
      const Buffer b = buffer(panel, A12.Height(), A12.Width());
      const int nb = A12.Height();
      auto &a = A12.Matrix();
      for(El::Int lj = 0; lj < A12.LocalWidth(); ++lj)
        {
          const El::Int g = A12.GlobalCol(lj);
          for(El::Int li = 0; li < A12.LocalHeight(); ++li)
            {
              const El::Int l = A12.GlobalRow(li);
              a.Ref(li, lj).Deserialize(reinterpret_cast<const El::byte *>(
                b.entries + (size_t(g) * nb + l) * entry_bytes));
            }
        }
    }

  private:
    Node_Panel_Share(MPI_Comm node_comm, const El::Int n, const int bsize,
                     const Multimodular_Blas_Config &config)
        : node_comm(node_comm)
    {
      MPI_Comm_rank(node_comm, &node_rank);
      // the largest panel: bsize rows (the largest prime count) and fewer
      // than n columns
      max_nb = bsize;
      max_cols = size_t(n);
      max_primes = multimodular_num_primes(bsize, config);
      entry_bytes = El::BigFloat().SerializedSize();
      const size_t residues = max_primes * size_t(max_nb) * max_cols;
      buffer_bytes = round_up(sizeof(long) * max_cols)
                     + round_up(sizeof(int) * max_cols)
                     + 2 * round_up(sizeof(int32_t) * residues)
                     + round_up(entry_bytes * size_t(max_nb) * max_cols);
      const MPI_Aint my_bytes = node_rank == 0 ? MPI_Aint(2 * buffer_bytes) : 0;
      std::byte *base = nullptr;
      MPI_Win_allocate_shared(my_bytes, 1, MPI_INFO_NULL, node_comm, &base,
                              &win);
      MPI_Aint bytes;
      int disp_unit;
      MPI_Win_shared_query(win, 0, &bytes, &disp_unit, &base);
      ASSERT_EQUAL(size_t(bytes), 2 * buffer_bytes);
      bases[0] = base;
      bases[1] = base + buffer_bytes;
      MPI_Win_lock_all(MPI_MODE_NOCHECK, win);
    }
    static size_t round_up(const size_t bytes) { return (bytes + 63) / 64 * 64; }

    struct Buffer
    {
      long *exp;
      int *len;
      int32_t *left, *right;
      std::byte *entries;
      size_t prime_stride;
    };
    // panel `panel`'s buffer, for an nb x n2 panel
    Buffer buffer(const int panel, const int nb, const El::Int n2) const
    {
      ASSERT(nb <= max_nb && size_t(n2) <= max_cols, DEBUG_STRING(nb),
             DEBUG_STRING(n2));
      std::byte *p = bases[panel % 2];
      Buffer b;
      const size_t residues = max_primes * size_t(max_nb) * max_cols;
      b.exp = reinterpret_cast<long *>(p);
      p += round_up(sizeof(long) * max_cols);
      b.len = reinterpret_cast<int *>(p);
      p += round_up(sizeof(int) * max_cols);
      b.left = reinterpret_cast<int32_t *>(p);
      p += round_up(sizeof(int32_t) * residues);
      b.right = reinterpret_cast<int32_t *>(p);
      p += round_up(sizeof(int32_t) * residues);
      b.entries = p;
      b.prime_stride = size_t(nb) * size_t(n2);
      return b;
    }

    MPI_Comm node_comm;
    int node_rank = 0;
    MPI_Win win;
    std::byte *bases[2] = {nullptr, nullptr};
    int max_nb = 0;
    size_t max_cols = 0, max_primes = 0, entry_bytes = 0, buffer_bytes = 0;
    // this rank's work space
    std::vector<long> exps;
    std::vector<int> lens;
    std::vector<int32_t> left, right, A_res, B_res;
  };

}

void multimodular_cholesky_upper_dist(El::DistMatrix<El::BigFloat> &A,
                                      const int block_size,
                                      const bool mm_diag,
                                      const Multimodular_Blas_Config &config,
                                      Multimodular_Cholesky_Dist_Timings &t,
                                      Timers *timers, const int node_mode)
{
  // Scoped SDPB timers per phase (summed over panels by the profile readers)
  std::optional<Scoped_Timer> phase;
  auto begin = [&](const char *name) {
    phase.reset();
    if(timers != nullptr)
      phase.emplace(*timers, name);
  };
  using namespace El;
  ASSERT_EQUAL(A.Height(), A.Width());
  ASSERT(A.ColDist() == MC && A.RowDist() == MR,
         "multimodular_cholesky_upper_dist: expected an [MC,MR] matrix");
  const Grid &grid = A.Grid();
  DistMatrix<BigFloat, STAR, STAR> A11_STAR_STAR(grid);
  DistMatrix<BigFloat, STAR, VR> A12_STAR_VR(grid);
  DistMatrix<BigFloat, STAR, MC> A12_STAR_MC(grid);
  DistMatrix<BigFloat, STAR, MR> A12_STAR_MR(grid);
  Matrix<BigFloat> A12T;

  const Int n = A.Height();
  const Int bsize = block_size > 0 ? block_size : Blocksize();
  std::unique_ptr<Node_Diag_Exchange> node_exchange;
  const bool node_diag = (node_mode & mmq_node_diag) != 0,
             node_factor = (node_mode & mmq_node_factor) != 0 && mm_diag;
  if((node_diag || node_factor) && n > 0)
    {
      begin("diag_setup");
      node_exchange = std::make_unique<Node_Diag_Exchange>(
        grid, size_t(Min(bsize, n)) * size_t(Min(bsize, n)));
    }
  std::vector<int> row_start, row_end;
  // The panel through node memory when the grid is on one node
  const auto share = Node_Panel_Share::make(grid, n, int(bsize), config);
  int panel = 0;
  for(Int k = 0; k < n; k += bsize, ++panel)
    {
      const Int nb = Min(bsize, n - k);
      const Range<Int> ind1(k, k + nb), ind2(k + nb, n);

      auto A11 = A(ind1, ind1);
      auto A12 = A(ind1, ind2);
      auto A22 = A(ind2, ind2);

      // diag: the copy of the diagonal block to every rank (sub-timer
      // gather, including any wait for the slowest rank's update) and its
      // factorization (factor)
      begin("diag");
      auto start = Clock::now();
      std::optional<Scoped_Timer> sub;
      if(timers != nullptr)
        sub.emplace(*timers, "gather");
      if(node_diag)
        node_exchange->all_gather(A11, A11_STAR_STAR);
      else
        A11_STAR_STAR = A11;
      sub.reset();
      t.diag_gather += seconds_since(start);
      const auto factor_start = Clock::now();
      if(timers != nullptr)
        sub.emplace(*timers, "factor");
      if(mm_diag)
        {
          // L = U^T from the upper triangle; the strictly upper part of
          // L is left as is (multimodular_cholesky_lower reads the lower)
          auto &a = A11_STAR_STAR.Matrix();
          Matrix<BigFloat> L(nb, nb);
          for(Int j = 0; j < nb; ++j)
            for(Int i = 0; i < nb; ++i)
              L(i, j) = i >= j ? a(j, i) : BigFloat(0);
          if(node_factor)
            node_cholesky_lower(L, *node_exchange, config, t.mm);
          else
            multimodular_cholesky_lower(L, config, t.mm);
          for(Int j = 0; j < nb; ++j)
            for(Int i = 0; i <= j; ++i)
              a(i, j) = L(j, i);
        }
      else
        {
          Cholesky(UPPER, A11_STAR_STAR);
        }
      sub.reset();
      t.diag_factor += seconds_since(factor_start);
      A11 = A11_STAR_STAR;
      t.diag += seconds_since(start);

      begin("panel");
      start = Clock::now();
      A12_STAR_VR.AlignWith(A22);
      A12_STAR_VR = A12;
      LocalTrsm(LEFT, UPPER, ADJOINT, NON_UNIT, BigFloat(1), A11_STAR_STAR,
                A12_STAR_VR);
      t.panel += seconds_since(start);

      if(share)
        {
          // Node_Panel_Share (above): the same update and A12, bit for
          // bit, without the two all-gathers
          begin("redist");
          start = Clock::now();
          share->publish(A12_STAR_VR, panel, config);
          t.redist_mc += seconds_since(start);
          t.redist += seconds_since(start);
          begin("update");
          start = Clock::now();
          {
            const Int m_loc = A22.LocalHeight(), n_loc = A22.LocalWidth();
            if(m_loc > 0 && n_loc > 0)
              {
                row_start.assign(n_loc, 0);
                row_end.resize(n_loc);
                Int i = 0;
                for(Int j = 0; j < n_loc; ++j)
                  {
                    const Int col = A22.GlobalCol(j);
                    while(i < m_loc && A22.GlobalRow(i) <= col)
                      ++i;
                    row_end[j] = int(i) - 1;
                  }
                share->update(A22, int(nb), panel, row_start, row_end, config,
                              t.mm);
              }
          }
          t.update += seconds_since(start);
          begin("redist");
          start = Clock::now();
          share->write_back(A12, panel);
          t.redist_back += seconds_since(start);
          t.redist += seconds_since(start);
          continue;
        }

      begin("redist");
      start = Clock::now();
      A12_STAR_MC.AlignWith(A22);
      A12_STAR_MR.AlignWith(A22);
      A12_STAR_MC = A12_STAR_VR;
      t.redist_mc += seconds_since(start);
      const auto mr_start = Clock::now();
      A12_STAR_MR = A12_STAR_VR;
      t.redist_mr += seconds_since(mr_start);
      t.redist += seconds_since(start);

      // Local trailing update, upper triangle in global indices:
      // C(i, j) -= sum_l A12_MC(l, i) A12_MR(l, j) for GlobalRow(i) <=
      // GlobalCol(j). Local rows are increasing in global row, so the rows
      // of local column j are a prefix 0..row_end[j].
      begin("update");
      start = Clock::now();
      {
        auto &C = A22.Matrix();
        const Int m_loc = A22.LocalHeight(), n_loc = A22.LocalWidth();
        if(m_loc > 0 && n_loc > 0)
          {
            const auto &a_mc = A12_STAR_MC.LockedMatrix();
            const auto &a_mr = A12_STAR_MR.LockedMatrix();
            ASSERT_EQUAL(a_mc.Width(), m_loc);
            ASSERT_EQUAL(a_mr.Width(), n_loc);
            A12T.Resize(m_loc, nb);
            for(Int l = 0; l < nb; ++l)
              for(Int i = 0; i < m_loc; ++i)
                A12T(i, l) = a_mc.Get(l, i);
            row_start.assign(n_loc, 0);
            row_end.resize(n_loc);
            Int i = 0;
            for(Int j = 0; j < n_loc; ++j)
              {
                const Int col = A22.GlobalCol(j);
                while(i < m_loc && A22.GlobalRow(i) <= col)
                  ++i;
                row_end[j] = int(i) - 1;
              }
            multimodular_gemm_sub(C, A12T, El::NORMAL, a_mr, row_start,
                                  row_end, config, t.mm);
          }
      }
      t.update += seconds_since(start);

      begin("redist");
      start = Clock::now();
      A12 = A12_STAR_MR;
      t.redist_back += seconds_since(start);
      t.redist += seconds_since(start);
    }
  phase.reset();
}

size_t
multimodular_cholesky_upper_dist_bytes(const int n, const int grid_height,
                                       const int block_size,
                                       const Multimodular_Blas_Config &config)
{
  if(n <= 0)
    return 0;
  // As in multimodular_block_factor_bytes(): at least 20 bits per prime
  const size_t bits = El::gmp::Precision() + config.guard_bits;
  const size_t num_primes = (2 * bits + 64) / 20 + 1;
  const size_t m_loc = (size_t(n) + grid_height - 1) / std::max(grid_height, 1);
  const size_t nb = block_size > 0 ? block_size : El::Blocksize();
  return sizeof(int32_t) * num_primes * m_loc * (config.column_chunk + nb)
         + sizeof(double) * m_loc * (config.column_chunk + nb);
}
