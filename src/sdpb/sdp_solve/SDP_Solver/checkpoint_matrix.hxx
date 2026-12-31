#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <algorithm>
#include <array>
#include <cstring>
#include <istream>
#include <ostream>
#include <vector>

// A matrix in a binary checkpoint: height and width (int64_t), then all
// elements, row by row, each as BigFloat::Serialize() writes it.
//
namespace Sdpb
{
// A number that can hold all words of the elements. If their width is not
// compiled, matrices have more words than the solver's precision needs, and
// a run that is stopped and goes on must not lose them.
inline BigFloat checkpoint_element(const Matrix &m)
{
  const mp_bitcnt_t matrix_bits = GMP_NUMB_BITS * (m.num_words() - 1);
  return BigFloat(0, std::max(gmp::Precision(), matrix_bits));
}

inline size_t checkpoint_elements_size(const Matrix &m)
{
  return size_t(m.Height()) * m.Width()
         * checkpoint_element(m).SerializedSize();
}

// Writes checkpoint_elements_size(m) bytes
inline void write_checkpoint_elements(const Matrix &m, uint8_t *element)
{
  BigFloat value = checkpoint_element(m);
  for(int64_t row = 0; row < m.Height(); ++row)
    for(int64_t column = 0; column < m.Width(); ++column)
      {
        m.Get(row, column, value);
        element = value.Serialize(element);
      }
}

inline std::vector<uint8_t> to_checkpoint_bytes(const Matrix &m)
{
  const std::array<int64_t, 2> sizes = {m.Height(), m.Width()};
  std::vector<uint8_t> bytes(sizeof(sizes) + checkpoint_elements_size(m));
  std::memcpy(bytes.data(), sizes.data(), sizeof(sizes));
  write_checkpoint_elements(m, bytes.data() + sizeof(sizes));
  return bytes;
}

// The elements of the next matrix in the stream, which must have the size of m
inline std::vector<uint8_t>
read_checkpoint_elements(std::istream &checkpoint_stream, const Matrix &m,
                         const mp_bitcnt_t bits)
{
  std::array<int64_t, 2> sizes;
  checkpoint_stream.read(reinterpret_cast<char *>(sizes.data()),
                         sizeof(sizes));
  SDPB_ASSERT(checkpoint_stream.good(),
              "Corrupted binary checkpoint file. For block with dimensions (",
              m.Height(), ",", m.Width(),
              "), error when reading height and width");
  SDPB_ASSERT(sizes[0] == m.Height() && sizes[1] == m.Width(),
              "Incompatible binary checkpoint file. Expected dimensions (",
              m.Height(), ",", m.Width(), "), but found (", sizes[0], ",",
              sizes[1], ")");
  std::vector<uint8_t> bytes(size_t(m.Height()) * m.Width()
                             * BigFloat(0, bits).SerializedSize());
  checkpoint_stream.read(reinterpret_cast<char *>(bytes.data()),
                         std::streamsize(bytes.size()));
  SDPB_ASSERT(checkpoint_stream.good(),
              "Corrupted binary checkpoint file. For block with dimensions (",
              m.Height(), ",", m.Width(), "), error when reading elements");
  return bytes;
}

inline void set_checkpoint_elements(const std::vector<uint8_t> &bytes,
                                    Matrix &m, const mp_bitcnt_t bits)
{
  const uint8_t *element = bytes.data();
  BigFloat value(0, bits);
  for(int64_t row = 0; row < m.Height(); ++row)
    for(int64_t column = 0; column < m.Width(); ++column)
      {
        element = value.Deserialize(element);
        m.Set(row, column, value);
      }
}

inline void
write_checkpoint_matrix(const Matrix &m, std::ostream &checkpoint_stream)
{
  const auto bytes = to_checkpoint_bytes(m);
  checkpoint_stream.write(reinterpret_cast<const char *>(bytes.data()),
                          std::streamsize(bytes.size()));
}

// X and Y are symmetric by definition, but a run can write an iterate with
// a small antisymmetric part. SDPB would never remove it: it acts on the
// Schur complement as an indefinite perturbation, and at some iteration its
// Cholesky decomposition fails, at any precision.
// Keep the lower triangle, and return true if this changes the block.
inline bool restore_symmetry(Matrix &block)
{
  Matrix difference(block);
  MakeSymmetric(UpperOrLower::LOWER, block);
  difference -= block;
  return MaxAbs(difference) != BigFloat(0);
}

inline constexpr size_t checkpoint_batch_bytes = size_t(1) << 30;

// Calls action(begin, end) for consecutive ranges of blocks, so that the
// bytes of one range (if it has more than one block) fit into 1 GB.
template <class Action>
void for_each_checkpoint_batch(const std::vector<Matrix> &blocks,
                               const size_t element_bytes,
                               const Action &action)
{
  size_t begin = 0, bytes = 0;
  for(size_t b = 0; b < blocks.size(); ++b)
    {
      const size_t block_bytes
        = size_t(blocks[b].Height()) * blocks[b].Width() * element_bytes;
      if(b > begin && bytes + block_bytes > checkpoint_batch_bytes)
        {
          action(begin, b);
          begin = b;
          bytes = 0;
        }
      bytes += block_bytes;
    }
  if(begin < blocks.size())
    action(begin, blocks.size());
}

// Threads convert the blocks, one thread writes them in their order
inline void write_checkpoint_blocks(const std::vector<Matrix> &blocks,
                                    std::ostream &checkpoint_stream)
{
  if(blocks.empty())
    return;
  for_each_checkpoint_batch(
    blocks, checkpoint_element(blocks.front()).SerializedSize(),
    [&](const size_t begin, const size_t end) {
      std::vector<std::vector<uint8_t>> bytes(end - begin);
      parallel_for(bytes.size(), [&](const size_t index) {
        bytes[index] = to_checkpoint_bytes(blocks[begin + index]);
      });
      for(const auto &block_bytes : bytes)
        checkpoint_stream.write(
          reinterpret_cast<const char *>(block_bytes.data()),
          std::streamsize(block_bytes.size()));
    });
}

}
