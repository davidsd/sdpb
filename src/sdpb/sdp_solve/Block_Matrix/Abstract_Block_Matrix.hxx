#pragma once

// Base class for Block_Vector, Block_Diagonal_Matrix etc.
//
// Each block is a matrix on one process. The operations below work on the
// blocks in parallel. Sums over blocks are accumulated in the order of the
// blocks, so results do not depend on the number of threads.

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <vector>

namespace Sdpb
{
// The sum of block_term(b) over all blocks b on all processes.
// Collective.
template <class Block_Term>
BigFloat sum_over_blocks(const size_t num_blocks, const Block_Term &block_term)
{
  std::vector<BigFloat> terms(num_blocks);
  parallel_for(num_blocks, [&](const size_t b) { terms[b] = block_term(b); });
  BigFloat local_sum(0);
  for(const auto &term : terms)
    local_sum += term;
  return mpi::AllReduce(local_sum, mpi::COMM_WORLD);
}

// Curiously Recurring Template Pattern ensures type safety for operator+= etc.
template <typename Derived> struct Abstract_Block_Matrix
{
  std::vector<Matrix> blocks;

  Abstract_Block_Matrix() = default;
  Abstract_Block_Matrix(const Abstract_Block_Matrix &other) { *this = other; }
  Abstract_Block_Matrix(Abstract_Block_Matrix &&other) noexcept = default;
  Abstract_Block_Matrix &operator=(const Abstract_Block_Matrix &other)
  {
    blocks.resize(other.blocks.size());
    parallel_for(blocks.size(),
                 [&](const size_t b) { blocks[b] = other.blocks[b]; });
    return *this;
  }
  Abstract_Block_Matrix &operator=(Abstract_Block_Matrix &&other) noexcept
    = default;

  virtual void add_block(size_t height) = 0;
  virtual ~Abstract_Block_Matrix() = default;

  // Utility functions and operators

  void set_zero()
  {
    parallel_for(blocks.size(), [&](const size_t b) { Zero(blocks[b]); });
  }

  void operator+=(const Derived &A)
  {
    SDPB_ASSERT_EQUAL(blocks.size(), A.blocks.size());
    parallel_for(blocks.size(),
                 [&](const size_t b) { blocks[b] += A.blocks[b]; });
  }
  void operator-=(const Derived &A)
  {
    SDPB_ASSERT_EQUAL(blocks.size(), A.blocks.size());
    parallel_for(blocks.size(),
                 [&](const size_t b) { blocks[b] -= A.blocks[b]; });
  }
  void operator*=(const BigFloat &c)
  {
    parallel_for(blocks.size(), [&](const size_t b) { blocks[b] *= c; });
  }

  // The maximal absolute value of the elements of M. Collective.
  [[nodiscard]] BigFloat max_abs() const
  {
    std::vector<BigFloat> block_max(blocks.size());
    parallel_for(blocks.size(),
                 [&](const size_t b) { block_max[b] = MaxAbs(blocks[b]); });
    BigFloat max = 0;
    for(const auto &value : block_max)
      max = std::max(value, max);
    return mpi::AllReduce(max, mpi::MAX, mpi::COMM_WORLD);
  }
};

// More utility functions

// A += alpha B
template <class Derived>
void axpy(const BigFloat &alpha, const Abstract_Block_Matrix<Derived> &B,
          Abstract_Block_Matrix<Derived> &A)
{
  SDPB_ASSERT_EQUAL(A.blocks.size(), B.blocks.size());
  parallel_for(A.blocks.size(),
               [&](const size_t b) { Axpy(alpha, B.blocks[b], A.blocks[b]); });
}

// Collective.
template <class Derived>
BigFloat dotu(const Abstract_Block_Matrix<Derived> &A,
              const Abstract_Block_Matrix<Derived> &B)
{
  SDPB_ASSERT_EQUAL(A.blocks.size(), B.blocks.size());
  return sum_over_blocks(A.blocks.size(), [&](const size_t b) {
    return Dotu(A.blocks[b], B.blocks[b]);
  });
}
}
