// Helpers shared by the fixed-width kernels in the
// distributed solver (compute_bilinear_pairings/fixed_width.cxx,
// compute_search_direction/fixed_width_solve.cxx): BigFloat DistMatrix ->
// F<L> arrays on every rank of a block's grid, a cache for matrices that are
// gathered more than once (checked by a hash of each rank's local limbs at
// every use), and the all-gather of work split over a grid's ranks.
#pragma once

#include "bigfloat.hxx"
#include "sdpb_util/assert.hxx"

#include <El.hpp>

#include <climits>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace fastsolve::dist
{
  inline uint64_t mix(uint64_t h, const uint64_t v)
  {
    h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    return h * 0xff51afd7ed558ccdULL;
  }
  // A hash of a DistMatrix's local entries (all of their limbs)
  inline uint64_t local_hash(const El::DistMatrix<El::BigFloat> &A)
  {
    uint64_t h = mix(mix(0, A.Height()), A.Width());
    const auto &M = A.LockedMatrix();
    for(El::Int j = 0; j < M.Width(); ++j)
      for(El::Int i = 0; i < M.Height(); ++i)
        {
          mpf_srcptr f = M.CRef(i, j).gmp_float.get_mpf_t();
          h = mix(h, (uint64_t)(int64_t)f->_mp_size);
          h = mix(h, (uint64_t)(int64_t)f->_mp_exp);
          const int size = f->_mp_size < 0 ? -f->_mp_size : f->_mp_size;
          for(int k = 0; k < size; ++k)
            h = mix(h, f->_mp_d[k]);
        }
    return h;
  }

  // M (all entries on this rank) -> out, column-major (row_major: row-major)
  template <int L>
  void convert(const El::Matrix<El::BigFloat> &M, std::vector<F<L>> &out,
               const bool row_major)
  {
    const El::Int h = M.Height(), w = M.Width();
    out.resize((size_t)h * w);
    for(El::Int j = 0; j < w; ++j)
      for(El::Int i = 0; i < h; ++i)
        out[row_major ? (size_t)i * w + j : (size_t)j * h + i]
          = fastsolve::from_bigfloat<L>(M.CRef(i, j));
  }
  // A DistMatrix's entries on every rank of its grid
  template <int L>
  void gather_convert(const El::DistMatrix<El::BigFloat> &A,
                      std::vector<F<L>> &out, const bool row_major)
  {
    if(A.Grid().Size() == 1)
      {
        convert<L>(A.LockedMatrix(), out, row_major);
        return;
      }
    El::DistMatrix<El::BigFloat, El::STAR, El::STAR> A_star(A);
    convert<L>(A_star.LockedMatrix(), out, row_major);
  }

  // Matrices that don't change between uses (the bases for a whole solve; L_X
  // and Y for a row's four search-direction calls): on grids of several ranks
  // their gathered copies are kept, keyed by the matrix and the layout, and
  // checked against a hash of each rank's local entries at every use.
  template <int L> struct Cached_Copy
  {
    const void *buffer = nullptr;
    El::Int height = 0, width = 0;
    uint64_t hash = 0;
    std::vector<F<L>> data;
  };
  template <int L>
  std::map<std::pair<const El::DistMatrix<El::BigFloat> *, bool>,
           Cached_Copy<L>> &
  solve_cache()
  {
    static std::map<std::pair<const El::DistMatrix<El::BigFloat> *, bool>,
                    Cached_Copy<L>>
      c;
    return c;
  }
  template <int L>
  const std::vector<F<L>> &
  cached_data(const El::DistMatrix<El::BigFloat> &B, std::vector<F<L>> &own,
              const bool row_major)
  {
    if(B.Grid().Size() == 1)
      {
        convert<L>(B.LockedMatrix(), own, row_major);
        return own;
      }
    auto &entry = solve_cache<L>()[{&B, row_major}];
    const uint64_t hash = local_hash(B);
    int stale = entry.buffer != B.LockedBuffer()
                || entry.height != B.Height() || entry.width != B.Width()
                || entry.hash != hash
                || entry.data.size() != (size_t)B.Height() * B.Width();
    // every rank of the grid takes part in the gather, or none
    stale = El::mpi::AllReduce(stale, El::mpi::MAX, B.Grid().Comm());
    if(stale)
      {
        gather_convert<L>(B, entry.data, row_major);
        entry.buffer = B.LockedBuffer();
        entry.height = B.Height();
        entry.width = B.Width();
        entry.hash = hash;
      }
    return entry.data;
  }

  // Items [begin(q), begin(q + 1)) of `items` on VC rank q of p
  inline int64_t split_begin(const int64_t items, const int q, const int p)
  {
    return (items * q) / p;
  }
  // Every rank's items of A (items of item_len entries, contiguous) to every
  // rank of the grid
  template <int L>
  void all_gather_split(std::vector<F<L>> &A, const int64_t items,
                        const int64_t item_len, const El::Grid &grid)
  {
    const int p = grid.Size();
    if(p == 1)
      return;
    const size_t item_bytes = (size_t)item_len * sizeof(F<L>);
    ASSERT((size_t)items * item_bytes < (size_t)INT_MAX,
           "fixedWidthBilinear: block too large for one MPI_Allgatherv: ",
           items, " x ", item_len);
    ASSERT(A.size() >= (size_t)(items * item_len), "fixedWidthBilinear: gather buffer too small");
    std::vector<int> counts(p), displacements(p);
    for(int r = 0; r < p; ++r)
      {
        const int64_t b0 = split_begin(items, r, p),
                      b1 = split_begin(items, r + 1, p);
        counts[r] = int((b1 - b0) * item_bytes);
        displacements[r] = int(b0 * item_bytes);
      }
    MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, A.data(),
                   counts.data(), displacements.data(), MPI_BYTE,
                   grid.VCComm().comm);
  }
}
