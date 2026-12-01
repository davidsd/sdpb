#pragma once

// Flat storage for the local part of a dense BigFloat block.
//
// An El::DistMatrix<El::BigFloat> entry is a 24-byte mpf struct in El's
// array plus its own heap block of _mp_prec + 1 limbs: 88 bytes resident at
// 256 bits for 32 bytes of number. Flat_Block keeps
// the same matrix as
//   - El's distribution metadata ([MC,MR] on the block's grid: height, width,
//     alignments, root), so El's grids, block mapping and indices are as for
//     the DistMatrix it was made from;
//   - every entry as one record of 1 + limbs mp_limb_t in a single array: a
//     header limb (the mpf's _mp_size and _mp_exp, 32 bits each), then the
//     mpf's limbs, limbs = _mp_prec + 1 of El's precision (the most an mpf
//     result holds). 7 limbs = 56 bytes at 256 bits, no per-entry heap;
//   - only the local columns that hold a nonzero entry (W = L^{-1} B is zero
//     wherever B's column is zero on the block).
//
// The conversions copy limbs: Flat_Block(M) and to_dist() give back M's
// values, sizes and exponents exactly (the mpf structs of a DistMatrix made
// by to_dist() hold the same _mp_size, _mp_exp and limbs as M's). An
// omitted column comes back as exact zeros (an mpf of size 0), which is what
// it held.
//
// No option chooses it: W (schur_off_diagonal) is stored this way (
// step 2), and the BigFloat form of a block exists only while a kernel that
// needs one (El::Gemv, the syrk's residue fill) reads it.

#include "Flat_Values.hxx"
#include "sdpb_util/cholesky_condition_number.hxx"

#include <El.hpp>

#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>

template <El::Dist U, El::Dist V> class Flat_Distributed_Block
{
public:
  Flat_Distributed_Block() = default;

  // An exact copy of M's local part. All of M's entries must have the
  // precision of El's default (El::gmp::Precision()).
  explicit Flat_Distributed_Block(const El::DistMatrix<El::BigFloat, U, V> &M)
  { assign(M); }

  void assign(const El::DistMatrix<El::BigFloat, U, V> &M,
              const std::vector<char> *output_columns = nullptr)
  {
    set_layout(M, M.Height(), M.Width());
    shared_ = nullptr;

    // the local columns with a nonzero entry
    column_slot_.assign(local_width_, -1);
    num_kept_ = 0;
    for(El::Int jLoc = 0; jLoc < local_width_; ++jLoc)
      {
        if(output_columns && output_columns->at(jLoc))
          column_slot_[jLoc] = num_kept_++;
        else
          for(El::Int iLoc = 0; iLoc < local_height_; ++iLoc)
            if(mpf_sgn(M.GetLocalCRef(iLoc, jLoc).gmp_float.get_mpf_t()) != 0)
              {
                column_slot_[jLoc] = num_kept_++;
                break;
              }
      }
    data_.resize(size_t(num_kept_) * local_height_);
    for(El::Int jLoc = 0; jLoc < local_width_; ++jLoc)
      if(column_slot_[jLoc] >= 0)
        for(El::Int iLoc = 0; iLoc < local_height_; ++iLoc)
          store(iLoc, jLoc,
                M.GetLocalCRef(iLoc, jLoc).gmp_float.get_mpf_t());
  }

  // Allocate a zero block with the distribution of layout. The anonymous
  // mapping starts with zero headers, including for wide-exponent storage.
  //
  // shared_records: instead of its own array, the block's
  // records are those of a node-shared array of the whole block, height x
  // width column-major, each record 2 + limbs() limbs (_mp_size, _mp_exp,
  // then the limbs: Shared_BigFloat_Array's layout). This is how W of a
  // block in the node's Trsm_Pool lives in the pool's B records, where the
  // pooled solve writes it, instead of in a second copy. The block then
  // owns no records; it writes zero headers into its own entries (the
  // records hold another iteration's values). The memory must outlive the
  // block's use.
  void zeros(const El::DistMatrix<El::BigFloat, U, V> &layout, El::Int height,
             El::Int width, const std::vector<char> *global_columns = nullptr,
             mp_limb_t *shared_records = nullptr)
  {
    set_layout(layout, height, width);
    column_slot_.assign(local_width_, -1);
    num_kept_ = 0;
    for(El::Int j = 0; j < local_width_; ++j)
      if(!global_columns || global_columns->at(GlobalCol(j)))
        column_slot_[j] = num_kept_++;
    shared_ = shared_records;
    if(shared_ == nullptr)
      {
        data_.resize(size_t(num_kept_) * local_height_);
        return;
      }
    data_.resize(0);
    shared_record_ = 2 + size_t(limbs_);
    for(El::Int j = 0; j < local_width_; ++j)
      for(El::Int i = 0; i < local_height_; ++i)
        {
          // The pooled solve reads even the structurally absent columns.
          mp_limb_t *r = shared_record(i, j);
          r[0] = 0;
          r[1] = 0;
        }
  }
  // the records are another array's (zeros(..., shared_records))
  bool shared_records() const { return shared_ != nullptr; }

  void publish(El::Int i, El::Int j, mpf_srcptr value)
  {
    const int slot = column_slot_.at(j);
    ASSERT(slot >= 0);
    ASSERT(record_view(slot, i, j)._mp_d == value->_mp_d);
    record_set_header(slot, i, j, value);
  }

  // GMP's limbs of an mpf result at El's precision: _mp_prec + 1
  static int value_limbs() { return Flat_Values::value_limbs(); }

  // El's metadata
  const El::Grid &Grid() const { return *grid_; }
  El::Int Height() const { return height_; }
  El::Int Width() const { return width_; }
  El::Int LocalHeight() const { return local_height_; }
  El::Int LocalWidth() const { return local_width_; }
  int ColAlign() const { return col_align_; }
  int RowAlign() const { return row_align_; }
  int ColShift() const { return col_shift_; }
  int RowShift() const { return row_shift_; }
  int ColStride() const { return col_stride_; }
  int RowStride() const { return row_stride_; }
  int Root() const { return root_; }
  El::Int GlobalRow(const El::Int iLoc) const
  {
    return col_shift_ + iLoc * col_stride_;
  }
  El::Int GlobalCol(const El::Int jLoc) const
  {
    return row_shift_ + jLoc * row_stride_;
  }
  // as El's IsLocalCol / IsLocalRow (every rank of the grid participates)
  bool IsLocalCol(const El::Int j) const
  {
    return j >= row_shift_ && j < width_ && (j - row_shift_) % row_stride_ == 0;
  }
  bool IsLocalRow(const El::Int i) const
  {
    return i >= col_shift_ && i < height_
           && (i - col_shift_) % col_stride_ == 0;
  }
  El::Int LocalCol(const El::Int j) const
  {
    return (j - row_shift_) / row_stride_;
  }
  El::Int LocalRow(const El::Int i) const
  {
    return (i - col_shift_) / col_stride_;
  }
  // local column jLoc holds a nonzero entry (and is stored)
  bool kept_column(const El::Int jLoc) const
  {
    return column_slot_[jLoc] >= 0;
  }
  El::Int num_kept_columns() const { return num_kept_; }
  int limbs() const { return limbs_; }

  // The entry (iLoc, jLoc) as a read-only mpf whose limbs are in the array
  // (no copy); an exact zero for an omitted column. Valid while the block is
  // alive and unchanged.
  __mpf_struct view(const El::Int iLoc, const El::Int jLoc) const
  {
    __mpf_struct v;
    v._mp_prec = limbs_ - 1;
    const int slot = column_slot_[jLoc];
    if(slot < 0)
      {
        v._mp_size = 0;
        v._mp_exp = 0;
        v._mp_d = const_cast<mp_limb_t *>(&zero_limb);
        return v;
      }
    return record_view(slot, iLoc, jLoc);
  }
  int sign(const El::Int iLoc, const El::Int jLoc) const
  {
    const int slot = column_slot_[jLoc];
    if(slot < 0)
      return 0;
    const int32_t size = record_view(slot, iLoc, jLoc)._mp_size;
    return (size > 0) - (size < 0);
  }

  // Set the entry (iLoc, jLoc) of a kept column to x exactly (x: at most
  // limbs() limbs, as any mpf at El's precision)
  void store(const El::Int iLoc, const El::Int jLoc, mpf_srcptr x)
  {
    const int slot = column_slot_[jLoc];
    ASSERT(slot >= 0, "Flat_Block::store(): column ", jLoc, " is not kept");
    if(shared_ == nullptr)
      {
        data_.store(index(slot, iLoc), x);
        return;
      }
    mp_limb_t *r = shared_record(iLoc, jLoc);
    const int n = std::abs(x->_mp_size);
    ASSERT(n <= limbs_);
    std::memcpy(r + 2, x->_mp_d, sizeof(mp_limb_t) * n);
    r[0] = static_cast<mp_limb_t>(long(x->_mp_size));
    r[1] = static_cast<mp_limb_t>(long(x->_mp_exp));
  }

  // Update a stored entry in place. The operation must keep its precision
  // and use GMP arithmetic accepting an aliased destination.
  template <class F> void update(El::Int iLoc, El::Int jLoc, F &&operation)
  {
    const int slot = column_slot_.at(jLoc);
    ASSERT(slot >= 0);
    auto x = record_view(slot, iLoc, jLoc);
    operation(&x);
    record_set_header(slot, iLoc, jLoc, &x);
  }

  // x := entry (iLoc, jLoc), exactly (x at El's precision)
  void get(const El::Int iLoc, const El::Int jLoc, El::BigFloat &x) const
  {
    const __mpf_struct v = view(iLoc, jLoc);
    copy_mpf(v, x.gmp_float.get_mpf_t());
  }

  // M := this block: M on the block's grid with its alignments and root,
  // the same values, sizes, exponents and limbs.
  void to_dist(El::DistMatrix<El::BigFloat, U, V> &M) const
  {
    to_dist(M, El::Range<El::Int>(0, height_), El::Range<El::Int>(0, width_));
  }

  // M := the submatrix (I, J), distributed as El's View of a DistMatrix
  // holding this block would be (alignments shifted by I.beg and J.beg).
  void to_dist(El::DistMatrix<El::BigFloat, U, V> &M,
               const El::Range<El::Int> I, const El::Range<El::Int> J) const
  {
    ASSERT(I.beg >= 0 && I.end <= height_ && I.beg <= I.end);
    ASSERT(J.beg >= 0 && J.end <= width_ && J.beg <= J.end);
    M.SetGrid(*grid_);
    M.Empty(false);
    M.SetRoot(root_);
    M.Align((col_align_ + I.beg) % col_stride_,
            (row_align_ + J.beg) % row_stride_);
    M.Resize(I.end - I.beg, J.end - J.beg);
    if(!M.Participating())
      return;
    ASSERT_EQUAL(M.ColStride(), col_stride_);
    ASSERT_EQUAL(M.RowStride(), row_stride_);
    const El::Int i0 = M.LocalHeight() > 0 ? LocalRow(I.beg + M.GlobalRow(0))
                                           : 0;
    auto &local = M.Matrix();
    for(El::Int jLoc = 0; jLoc < M.LocalWidth(); ++jLoc)
      {
        const El::Int source_col = LocalCol(J.beg + M.GlobalCol(jLoc));
        for(El::Int iLoc = 0; iLoc < M.LocalHeight(); ++iLoc)
          copy_mpf(view(i0 + iLoc, source_col),
                   local.Ref(iLoc, jLoc).gmp_float.get_mpf_t());
      }
  }

  El::DistMatrix<El::BigFloat, U, V> dense() const
  {
    El::DistMatrix<El::BigFloat, U, V> M(Grid());
    to_dist(M);
    return M;
  }

  El::mpi::Comm DistComm() const { return Grid().VCComm(); }
  bool Participating() const { return Grid().InGrid(); }
  bool IsLocal(El::Int i, El::Int j) const
  { return Participating() && IsLocalRow(i) && IsLocalCol(j); }
  El::BigFloat local_value(El::Int i, El::Int j) const
  {
    El::BigFloat x;
    get(i, j, x);
    return x;
  }

  // Bytes held: the records, the column map and the object
  size_t allocated_bytes() const
  {
    return sizeof(*this) + sizeof(int) * column_slot_.capacity()
           + data_.heap_bytes();
  }

  // local entries of the dense block (kept or not)
  size_t dense_entries() const { return size_t(local_height_) * local_width_; }

private:
  void set_layout(const El::DistMatrix<El::BigFloat, U, V> &M, El::Int height,
                  El::Int width)
  {
    grid_ = &M.Grid();
    height_ = height;
    width_ = width;
    col_align_ = M.ColAlign();
    row_align_ = M.RowAlign();
    root_ = M.Root();
    col_shift_ = M.ColShift();
    row_shift_ = M.RowShift();
    col_stride_ = M.ColStride();
    row_stride_ = M.RowStride();
    local_height_
      = M.Participating() ? El::Length(height, col_shift_, col_stride_) : 0;
    local_width_
      = M.Participating() ? El::Length(width, row_shift_, row_stride_) : 0;
    limbs_ = value_limbs();
  }

  // dst := src, limb for limb (dst at El's precision, so its limbs hold
  // src's _mp_size limbs)
  static void copy_mpf(const __mpf_struct &src, mpf_ptr dst)
  {
    const int n = src._mp_size < 0 ? -src._mp_size : src._mp_size;
    ASSERT(n <= dst->_mp_prec + 1, "Flat_Block: precision ",
           dst->_mp_prec, " limbs cannot hold ", n);
    if(n > 0)
      std::memcpy(dst->_mp_d, src._mp_d, sizeof(mp_limb_t) * n);
    dst->_mp_size = src._mp_size;
    dst->_mp_exp = src._mp_exp;
  }
  size_t index(int slot, El::Int iLoc) const
  { return size_t(slot) * local_height_ + iLoc; }
  // the record of the entry (iLoc, jLoc) in the shared array
  mp_limb_t *shared_record(El::Int iLoc, El::Int jLoc) const
  {
    return shared_
           + (size_t(GlobalRow(iLoc)) + size_t(GlobalCol(jLoc)) * height_)
               * shared_record_;
  }
  // the entry of a kept column (slot = its column slot)
  __mpf_struct record_view(int slot, El::Int iLoc, El::Int jLoc) const
  {
    if(shared_ == nullptr)
      return data_.view(index(slot, iLoc));
    const mp_limb_t *r = shared_record(iLoc, jLoc);
    __mpf_struct v;
    v._mp_prec = limbs_ - 1;
    v._mp_size = static_cast<int>(static_cast<long>(r[0]));
    v._mp_exp = static_cast<long>(r[1]);
    v._mp_d = const_cast<mp_limb_t *>(r + 2);
    return v;
  }
  void record_set_header(int slot, El::Int iLoc, El::Int jLoc, mpf_srcptr x)
  {
    if(shared_ == nullptr)
      {
        data_.set_header(index(slot, iLoc), x);
        return;
      }
    mp_limb_t *r = shared_record(iLoc, jLoc);
    ASSERT(x->_mp_d == r + 2);
    ASSERT(std::abs(x->_mp_size) <= limbs_);
    r[0] = static_cast<mp_limb_t>(long(x->_mp_size));
    r[1] = static_cast<mp_limb_t>(long(x->_mp_exp));
  }

  static constexpr mp_limb_t zero_limb = 0;
  const El::Grid *grid_ = nullptr;
  El::Int height_ = 0, width_ = 0, local_height_ = 0, local_width_ = 0;
  int col_align_ = 0, row_align_ = 0, root_ = 0, col_shift_ = 0,
      row_shift_ = 0, col_stride_ = 1, row_stride_ = 1;
  int limbs_ = 0;
  std::vector<int> column_slot_;
  int num_kept_ = 0;
  Flat_Values data_;
  mp_limb_t *shared_ = nullptr;
  size_t shared_record_ = 0;
};

using Flat_Block = Flat_Distributed_Block<El::MC, El::MR>;

inline El::BigFloat cholesky_condition_number(const Flat_Block &matrix)
{
  return cholesky_diagonal_ratio(
    matrix, [&](int i, int j) { return matrix.local_value(i, j); });
}

// The Flat_Block form of a Block_Matrix: W = L^{-1} B (schur_off_diagonal),
// one block per Schur block, all of width `width`
struct Flat_Block_Matrix
{
  size_t width{};
  std::vector<Flat_Block> blocks;
};

inline size_t get_allocated_bytes(const Flat_Block_Matrix &m)
{
  size_t result = sizeof(m);
  for(const auto &block : m.blocks)
    result += block.allocated_bytes();
  return result;
}
