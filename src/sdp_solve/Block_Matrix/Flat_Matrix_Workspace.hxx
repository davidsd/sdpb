#pragma once

#include "Flat_Block_Matrix.hxx"

// An Elemental view of flat limbs. El receives live BigFloat
// objects and its normal distribution metadata. Only the GMP descriptors
// are assembled. No input limb is copied or owned by the view.
//
// Every descriptor is a constructed C++ object. Release its initial GMP
// allocation before borrowing. On destruction give it a fresh owned GMP zero
// before invoking its destructor. A borrowed limb pointer is never freed.
template <El::Dist U, El::Dist V> class Flat_Distributed_Workspace
{
  using F = El::BigFloat;
  using Dist = El::DistMatrix<F, U, V>;
  using Block = Flat_Distributed_Block<U, V>;
  using Range = El::Range<El::Int>;

public:
  Flat_Distributed_Workspace() = default;
  Flat_Distributed_Workspace(const Flat_Distributed_Workspace &) = delete;
  Flat_Distributed_Workspace &
  operator=(const Flat_Distributed_Workspace &) = delete;
  ~Flat_Distributed_Workspace() { release(); }

  const Dist &read(const Block &source)
  { return read(source, Range(0, source.Height()), Range(0, source.Width())); }

  const Dist &read(const Block &source, Range rows, Range cols)
  {
    ASSERT(0 <= rows.beg && rows.beg <= rows.end
           && rows.end <= source.Height());
    ASSERT(0 <= cols.beg && cols.beg <= cols.end
           && cols.end <= source.Width());
    matrix.Empty();
    const auto i0
      = El::Length(rows.beg, source.ColShift(), source.ColStride());
    const auto j0
      = El::Length(cols.beg, source.RowShift(), source.RowStride());
    const auto height
      = source.Participating()
          ? El::Length(rows.end, source.ColShift(), source.ColStride()) - i0
          : 0;
    const auto width
      = source.Participating()
          ? El::Length(cols.end, source.RowShift(), source.RowStride()) - j0
          : 0;
    const size_t count = size_t(height) * width;
    reserve(count);
    for(El::Int j = 0; j < width; ++j)
      for(El::Int i = 0; i < height; ++i)
        *headers[i + size_t(j) * height].gmp_float.get_mpf_t()
          = source.view(i0 + i, j0 + j);
    matrix.LockedAttach(rows.end - rows.beg, cols.end - cols.beg,
                        source.Grid(),
                        (source.ColAlign() + rows.beg) % source.ColStride(),
                        (source.RowAlign() + cols.beg) % source.RowStride(),
                        headers, std::max<El::Int>(1, height), source.Root());
    return matrix;
  }

  // Sparse sources provide only their nonzero descriptors. The remaining
  // descriptors refer to the same read-only zero.
  template <class Fill>
  const Dist &read_sparse(const Dist &layout, El::Int h, El::Int w, Fill fill)
  {
    matrix.Empty();
    const auto local_h = El::Length(h, layout.ColShift(), layout.ColStride());
    const auto local_w = El::Length(w, layout.RowShift(), layout.RowStride());
    const size_t count = size_t(local_h) * local_w;
    reserve(count);
    El::BigFloat zero(0);
    auto z = *zero.gmp_float.get_mpf_t();
    z._mp_d = &zero_limb;
    for(size_t k = 0; k < count; ++k)
      *headers[k].gmp_float.get_mpf_t() = z;
    fill([&](El::Int i, El::Int j, const __mpf_struct &value) {
      *headers[i + size_t(j) * local_h].gmp_float.get_mpf_t() = value;
    });
    matrix.LockedAttach(h, w, layout.Grid(), layout.ColAlign(),
                        layout.RowAlign(), headers,
                        std::max<El::Int>(1, local_h), layout.Root());
    return matrix;
  }

  // Compute into the records themselves. A structurally omitted column
  // uses the workspace's normal GMP zeros. Check it before discarding it.
  template <class Action> void write(Block &target, Action &&action)
  {
    matrix.Empty();
    const auto h = target.LocalHeight(), w = target.LocalWidth();
    reserve(size_t(h) * w);
    // El may write intermediate results in a structurally zero column;
    // give each such entry its own writable space for the whole action.
    const size_t limbs = target.limbs();
    const size_t missing = size_t(w - target.num_kept_columns()) * h * limbs;
    if(missing > zero_capacity)
      {
        zero_limbs.reset(new mp_limb_t[missing]);
        zero_capacity = missing;
      }
    size_t next_zero = 0;
    for(El::Int j = 0; j < w; ++j)
      for(El::Int i = 0; i < h; ++i)
        {
          auto &entry = *headers[i + size_t(j) * h].gmp_float.get_mpf_t();
          entry = target.view(i, j);
          if(!target.kept_column(j))
            {
              entry._mp_d = zero_limbs.get() + next_zero;
              next_zero += limbs;
            }
        }
    matrix.Attach(target.Height(), target.Width(), target.Grid(),
                  target.ColAlign(), target.RowAlign(), headers,
                  std::max<El::Int>(1, h), target.Root());
    action(matrix);
    ASSERT(matrix.LockedBuffer() == headers || !h || !w);
    for(El::Int j = 0; j < w; ++j)
      for(El::Int i = 0; i < h; ++i)
        {
          const auto x = headers[i + size_t(j) * h].gmp_float.get_mpf_t();
          if(target.kept_column(j))
            target.publish(i, j, x);
          else
            ASSERT(!mpf_sgn(x), "a structurally zero output column changed");
        }
    matrix.Empty();
  }

  // The kernel must bind every descriptor it reads to live records.
  // The view ends before any other use of this workspace.
  template <class Action> void local_view(El::Int h, El::Int w, Action action)
  {
    matrix.Empty();
    reserve(size_t(h) * w);
    El::Matrix<F> local;
    local.Attach(h, w, headers, std::max<El::Int>(1, h));
    action(local);
  }

  // Independent RHS columns on a single-rank grid. Present just the
  // stored columns, in their original order, with the ordinary leading
  // dimension. The caller chooses its kernel from the original width.
  template <class Action>
  void write_local_columns(Block &target, Action action)
  {
    ASSERT_EQUAL(target.Grid().Size(), 1);
    const auto h = target.LocalHeight();
    local_view(h, target.num_kept_columns(), [&](auto &local) {
      El::Int col = 0;
      for(El::Int j = 0; j < target.LocalWidth(); ++j)
        if(target.kept_column(j))
          {
            for(El::Int i = 0; i < h; ++i)
              *local.Ref(i, col).gmp_float.get_mpf_t() = target.view(i, j);
            ++col;
          }
      action(local);
      col = 0;
      for(El::Int j = 0; j < target.LocalWidth(); ++j)
        if(target.kept_column(j))
          {
            for(El::Int i = 0; i < h; ++i)
              target.publish(i, j, local.CRef(i, col).gmp_float.get_mpf_t());
            ++col;
          }
    });
  }

private:
  void reserve(size_t count)
  {
    if(count <= capacity)
      return;
    release();
    headers = allocator.allocate(count);
    capacity = count;
    try
      {
        while(initialized < count)
          {
            auto p = headers + initialized;
            ::new(static_cast<void *>(p)) F(1, mp_bitcnt_t(1));
            mpf_clear(p->gmp_float.get_mpf_t());
            *p->gmp_float.get_mpf_t() = {};
            ++initialized;
          }
      }
    catch(...)
      {
        release();
        throw;
      }
  }

  void release()
  {
    matrix.Empty();
    for(size_t i = 0; i < initialized; ++i)
      {
        // The mpf holds borrowed storage. Reinitialize its descriptor
        // without clearing that storage, then destroy the owning object.
        mpf_init2(headers[i].gmp_float.get_mpf_t(), 1);
        std::destroy_at(headers + i);
      }
    if(headers)
      allocator.deallocate(headers, capacity);
    headers = nullptr;
    capacity = initialized = 0;
  }

  std::allocator<F> allocator;
  F *headers = nullptr;
  size_t capacity = 0, initialized = 0;
  mp_limb_t zero_limb = 0;
  size_t zero_capacity = 0;
  std::unique_ptr<mp_limb_t[]> zero_limbs;
  Dist matrix;
};

using Flat_Matrix_Workspace = Flat_Distributed_Workspace<El::MC, El::MR>;
