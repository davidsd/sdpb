#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/kernels/residue_product.hxx"
#include "sdpb/matrix/with_words.hxx"

#include <array>
#include <atomic>
#include <variant>

namespace Sdpb
{
// Keep the storage address stable across moves of a Matrix. The variant
// owns an array of the actual number type at the selected precision.
struct Matrix::Storage
{
  const int64_t height, width;
  const int words;
#define SDPB_ARRAY(L) , kernels::Array<kernels::Fixed_Float<L>>
  std::variant<std::monostate SDPB_FOR_EACH_WORDS(SDPB_ARRAY)> entries;
#undef SDPB_ARRAY

  // Preparation and reads are separate phases from writes. During a
  // parallel write, only the first writer clears these pointers. All
  // other writers touch only their own disjoint entries.
  std::atomic<bool> prepared{false};
  std::array<std::shared_ptr<const kernels::Residue_Matrix>, 2> residues;
  Storage(int64_t height, int64_t width);
};

namespace kernels
{
// Internal, typed access for one kernel call. No writable pointer escapes
// to a caller of the solver. In particular, a long lived Matrix_View only
// stores coordinates and must pass through write() again on each use.
struct Matrix_Access
{
  template <int L>
  static Array_View<const Fixed_Float<L>> read(Const_Matrix_View A)
  {
    return std::get<Array<Fixed_Float<L>>>(A.owner->entries)
      .view()
      .block(A.row, A.column, A.height, A.width);
  }

  template <int L> static Array_View<Fixed_Float<L>> write(Matrix_View A)
  {
    auto &owner = *A.owner;
    if(owner.prepared.load() && owner.prepared.exchange(false))
      owner.residues = {};
    const auto &r = A.rectangle;
    return std::get<Array<Fixed_Float<L>>>(owner.entries)
      .view()
      .block(r.row, r.column, r.height, r.width);
  }

  static bool overlap(Const_Matrix_View A, Const_Matrix_View B)
  {
    return A.owner == B.owner && A.row < B.row + B.height
           && B.row < A.row + A.height && A.column < B.column + B.width
           && B.column < A.column + A.width;
  }

  // For entrywise operations, an input may be the output itself.
  // Shifted overlap would read overwritten entries, possibly in parallel.
  static bool entrywise_safe(Const_Matrix_View input, Const_Matrix_View output)
  {
    return !overlap(input, output)
           || (input.row == output.row && input.column == output.column
               && input.height == output.height
               && input.width == output.width);
  }
  static size_t index(Residues_Of vectors)
  {
    switch(vectors)
      {
      case Residues_Of::rows: return 0;
      case Residues_Of::columns: return 1;
      }
    SDPB_LOGIC_ERROR("Unknown value of Residues_Of");
  }

  // Those that keep_residues() has stored, if A is the whole matrix and they
  // have this number of digits
  template <int L>
  static std::shared_ptr<const Residue_Matrix>
  residues(Const_Matrix_View A, Residues_Of vectors, int digits)
  {
    if(A.height == A.owner->height && A.width == A.owner->width)
      {
        const auto &kept = A.owner->residues.at(index(vectors));
        if(kept && kept->num_bits == digits * digit_bits)
          return kept;
      }
    return std::make_shared<const Residue_Matrix>(vectors, digits, read<L>(A));
  }
};

inline size_t allocated_bytes(const Residue_Matrix &A)
{
  return A.residues.size() * sizeof(float)
         + A.exponents.capacity() * sizeof(int32_t)
         + (A.begin.capacity() + A.end.capacity()) * sizeof(size_t);
}

template <int L> BigFloat to_BigFloat(const Fixed_Float<L> &x)
{
  BigFloat result;
  // Ordinary scalar results use process precision. A checkpoint
  // supplies its own destination to Matrix::Get to retain all words.
  set_mpf(result.gmp_float.get_mpf_t(), x);
  return result;
}
template <int L> Fixed_Float<L> from_BigFloat(const BigFloat &x)
{
  return from_mpf<L>(x.gmp_float.get_mpf_t());
}
}
}
